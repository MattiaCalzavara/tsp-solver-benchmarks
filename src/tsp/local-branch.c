#include "tsp-internal.h"
#include "debug.h"
#include "tsp.h"

#ifndef _NO_CPLEX

#include "cpx.h"

static int iAddLBConstraint(CPXENVptr env, CPXLPptr lp, double *x, int *ind, const int *beg, const double *val, int k, int n)
{
    int status = 0;
    int vars = Edges(n);

    int newRowIndex = CPXgetnumrows(env, lp);

    int nnz = 0;
    double rhs = 0.0;
    char sense = 'G';
    for (int j = 0; j < vars; j++) 
    {
        if(x[j] > 0.5)
        {
            ind[nnz] = j;
            rhs += 1.0;
            nnz++;
        }   
    }
    rhs -= (double)k;

    status = CPXaddrows(env, lp, 0, 1, nnz, &rhs, &sense, beg, ind, val, NULL, NULL);
    TSP_ASSERT(DBG_LOW, status == 0, "Failed to add local branch constraint! [k=%d]", k);

    return newRowIndex;
}
TSPError LocalBranchRefine(Instance *inst, int k, int steps)
{
    if(k <= 0 || steps <= 0)
        return TSP_INVALID_REFINEMENT_PARAMS;

    int prevTimeLimit = inst->TimeLimit;
    inst->TimeLimit = TSP_MIN(inst->TimeLimit, 10);
    VariableNeighborhoodSearch(inst, &inst->BestSol, KICK_3OPT, .5f, 3.f);
    inst->TimeLimit = prevTimeLimit - 10;

    TSP_LOG(LOG_INFO, "Refining with Local Branch...");
    int n = inst->NodeCount;
    int vars = Edges(n);

    Solution sol = SOLUTION_INITN(n);
    Solution_Copy(&sol, &inst->BestSol, n);

    CPXENVptr env;
    CPXLPptr  lp;
    int logMode = LOG_LEVEL >= LOG_INFO ? CPX_ON : CPX_OFF;
    iCallbackData data;
    InitCPXProblem(&env, &lp, &data, inst, &sol, PatchSolutionExact, logMode, inst->MaxThreads, 2);
    
    int    *ind = (int   *)malloc(vars * sizeof(int));
    int    *beg = (int   *)malloc(vars * sizeof(int));
    double *val = (double*)malloc(vars * sizeof(double));
    double *x   = (double*)malloc(vars * sizeof(double));
    TSP_ASSERT(DBG_ALWAYS, x && val && beg && ind, "Out of memory!");

    double cost = sol.Cost;

    for (int i = 0; i < vars; i++) 
    {
        beg[i] = 0;
        val[i] = 1.0;
    }

    Seq2X(x, sol.Seq, n);

    int status = 0;
    int persistence = 0; // checks whether the algorithm hitted a plateau
    while(!TimeLimitExceeded(inst))
    {
        int rowIdx = iAddLBConstraint(env, lp, x, ind, beg, val, k, n);
        
        double remainingTime = (double)(inst->TimeLimit - (time(NULL) - inst->StartTime));
        remainingTime = TSP_CLAMP(remainingTime, 0.1, (double)inst->TimeLimit / steps);
        CPXsetdblparam(env, CPXPARAM_TimeLimit, remainingTime);

        status = CPXmipopt(env, lp);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to optimize the cplex problem!");

        int solstat = CPXgetstat(env, lp);
        if (solstat == CPXMIP_OPTIMAL       ||  
            solstat == CPXMIP_OPTIMAL_TOL   || 
            solstat == CPXMIP_TIME_LIM_FEAS)
        {
            switch(solstat)
            {
            case CPXMIP_OPTIMAL:
            case CPXMIP_OPTIMAL_TOL:
                k += 5;
                TSP_LOG(LOG_INFO, "Optimal solution found in time. Incrementing k: %d -> %d", k - 5, k);
                break;
            case CPXMIP_TIME_LIM_FEAS:
                if(k - 5 < 5)
                {
                    TSP_LOG(LOG_INFO, "Optimal solution not found in time. Fixing k: %d -> %d", k, 5);
                    k = 5;
                }
                else 
                {
                    k -= 5;
                    TSP_LOG(LOG_INFO, "Optimal solution not found in time. Decrementing k: %d -> %d", k + 5, k);
                }
                break;
            }
            
            double newCost = 0.0;
            CPXgetmipobjval(env, lp, &newCost);

            if(newCost < cost)
            {
                CPXgetmipx(env, lp, x, 0, vars - 1);
                X2Seq(sol.Seq, x, n);

                status = CPXgetmipobjval(env, lp, &sol.Cost);
                TSP_ASSERT(DBG_LOW, status == 0, "Failed to access solution cost!");
                Instance_UpdateSolution_Copy(inst, sol);
                cost = newCost;
            }
            else persistence++; 

            if(persistence >= 10)
            {
                TSP_LOG(LOG_INFO, "Stuck, trying to explore another neighbor!");
                int kicks = TSP_MAX((int)(n * .05f), 6);
                for(int i = 0; i < kicks; i++)
                    Kick2opt(inst, &sol, &inst->Rand);
                Improve2OPT(inst, &sol);

                Seq2IndVal(ind, val, sol.Seq, n);
                // Register the MIP Start
                int effort = CPX_MIPSTART_CHECKFEAS; // Tell CPLEX to check it and use it
                int startIdx = 0;
                status = CPXchgmipstarts(env, lp, 1, &startIdx, n, beg, ind, val, &effort);
                TSP_ASSERT(DBG_LOW, status == 0, "Error during CPLEX solution initialization!");

                Seq2X(x, sol.Seq, n);
                persistence = 0;
                cost = sol.Cost;
                
                TSP_IFPLOTTING(PlotTour(inst->Coords, &inst->BestSol, &sol, n));
                TSP_IFPLOTTING(PlotCosts(inst->BestSol.Cost, sol.Cost));
            }
        }
        else TSP_LOG(LOG_WARN, "Solution not found!");
        
        status = CPXdelrows(env, lp, rowIdx, rowIdx);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to reset bounds!");

        TSP_IFPLOTTING(PlotTour(inst->Coords, &inst->BestSol, &sol, n));
        TSP_IFPLOTTING(PlotCosts(inst->BestSol.Cost, sol.Cost));
    }

    free(x);
    free(ind);
    free(val);
    free(beg);
    
    CallbackData_Destroy(&data);
    Solution_Destroy(&sol);
    CPXfreeprob(env, &lp);
    CPXcloseCPLEX(&env);
    return TSP_OK;
}
#else 

TSPError LocalBranchRefine(Instance *, int, int)
{
    TSP_LOG(LOG_ERROR, "CPLEX functionalities are not available without license!");
    return TSP_NO_CPLEX;
}

#endif //!_NO_CPLEX

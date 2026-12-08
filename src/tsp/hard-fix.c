#include "tsp-internal.h"
#include "debug.h"
#include "tsp.h"

#ifndef _NO_CPLEX

#include "cpx.h"

static inline float iFixingProb(int persist, float norm, float top, float bottom, float rate) { return top - (top - bottom) * expf(-rate * persist / norm);  }
static inline float iFixingProbFlip(int persist, float norm, float top, float bottom, float rate) { return bottom + (top - bottom) * expf(-rate * persist / norm);  }

/*}*
 * @brief Selects a random subset of edges to be fixed during the Hard Fixing refinement.
 * 
 * This function determines which edges of the current solution should be "frozen" 
 * (hard fixed) in the next CPLEX optimization phase. The selection is stochastic but 
 * guided by the persistence of each edge (how many consecutive iterations it has survived).
 * It supports alternating behaviors (most-recent vs least-recent) via the flip parameter 
 * to balance intensification and diversification.
 * 
 * @param ind Array to store the flattened indices of the selected edges.
 * @param seq The current sequence of nodes representing the tour.
 * @param n The number of nodes in the instance.
 * @param persistances Array containing the persistence score for each possible edge.
 * @param totPersistance The sum of all persistence scores.
 * @param flip Boolean flag to alternate between fixing high-persistence or low-persistence edges.
 * @return The number of edges selected to be fixed.
 */
static int iRandConstraintSubset(int *ind, int *seq, int n, int *persistances, int totPersistance, bool flip, unsigned int *rand)
{
    // This function is structured such that it holds zero variance in the probability distribution.
    int *order = (int*)malloc(n * sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, order, "Out of memory!");

    for (int k = 0; k < n; k++) 
        order[k] = k;
    // shuffle
    for (int k = n - 1; k > 0; k--)
    {
        int r = Rand(rand) % (k + 1);
        int swp  = order[k];
        order[k] = order[r];
        order[r] = swp;
    }

    int count = 0;
    float sum = (float)Rand(rand) / TSP_RAND_MAX;

    int startLoose = 200;
    int endFixed   = 200;
    float norm   = TSP_MAX(1.f, (float)totPersistance / n);
    float top    = TSP_CLAMP((float)endFixed / n, .95f, 1.f);        // at most  200 fixed
    float bottom = TSP_CLAMP((float)(n - startLoose) / n, .4f, top); // at least 200 loose
    float rate   = 1.f;

    for (int k = 0; k < n; k++) 
    {
        int p = order[k];
        int q = (p == 0) ? n - 1 : p - 1;
        
        int i = seq[q];
        int j = seq[p];
        int e = XPos(i, j, n);

        float prob;// = 0.8f;
        if(flip) prob = iFixingProb(persistances[e], norm, top, bottom, rate);
        else     prob = iFixingProbFlip(persistances[e], norm, top, bottom, rate);
        
        sum += prob;
        if(sum >= 1.f)
        {
            ind[count] = e;
            count++;
            sum -= 1.f; // reset
        }
        i = j;
    }

    free(order);
    return count;
}
/*
  combines the speed of heuristics with the exactness of CPLEX.
  It takes the current best solution, fixes a large percentage (e.g., 80-90%) of its edges, 
  and tasks CPLEX with optimally reconnecting the remaining free nodes within a short time limit.
  This process is iteratively repeated, stochastically choosing different subsets of edges to fix 
  based on their persistence, allowing the exploration of massive k-opt neighborhoods.
 */ 
TSPError HardFixingRefine(Instance *inst)
{
    TSP_LOG(LOG_INFO, "Refining with Hard Fixing...");
    TSP_ASSERT(DBG_LOW, inst, "Null instance!");
    int n = inst->NodeCount;
    int vars = Edges(n);

    Solution sol = SOLUTION_INITN(n);
    Solution_Copy(&sol, &inst->BestSol, n);

    CPXENVptr env;
    CPXLPptr  lp;
    int logMode = LOG_LEVEL >= LOG_INFO ? CPX_ON : CPX_OFF;
    iCallbackData data;
    InitCPXProblem(&env, &lp, &data, inst, &sol, PatchSolutionExact, logMode, inst->MaxThreads, 2);

    int totPersistance = 0;
    int *persistances = (int*)calloc(vars, sizeof(int));
    int    *ind = (int   *)malloc(vars * sizeof(int));
    double *val = (double*)malloc(vars * sizeof(double));
    double *x   = (double*)malloc(vars * sizeof(double));
    char   *sns = (char  *)malloc(vars * sizeof(char));
    double *resetVal = (double*)malloc(vars * sizeof(double));
    TSP_ASSERT(DBG_ALWAYS, persistances && ind && val && x && sns && resetVal, "Out of memory!");

    for (int i = 0; i < vars; i++) 
    {
        val[i] = 1.0;
        sns[i] = 'L';
        resetVal[i] = 0.0;
    }

    int status = 0;
    int stuck = 0; // Counts the number of iteration where the algorithm is stuck
    bool intensify = true;

    while(!TimeLimitExceeded(inst))
    {
        // Update intensify/diversify flag 
        if(intensify && stuck >= 1)
        {
            intensify = false;
            stuck = 0;
        }
        else if(!intensify && stuck == 0)
        {
            intensify = true;
        }

        TSP_LOG(LOG_INFO, "Running in %s mode", intensify ? "most-recent (Intensification)" : "least-recent (Diversification)");
        int nnz = iRandConstraintSubset(ind, sol.Seq, n, persistances, totPersistance, intensify, &inst->Rand);
        TSP_LOG(LOG_INFO, "Found a subset of %d edges to fix!", nnz);

        status = CPXchgbds(env, lp, nnz, ind, sns, val);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to change bounds!");

        double remainingTime = (double)(inst->TimeLimit - (time(NULL) - inst->StartTime));
        remainingTime = TSP_CLAMP(remainingTime, 0.1, 5);
        CPXsetdblparam(env, CPXPARAM_TimeLimit, remainingTime);
    
        status = CPXmipopt(env, lp);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to optimize problem!");
        

        int solstat = CPXgetstat(env, lp);
        if (solstat == CPXMIP_OPTIMAL       ||  
            solstat == CPXMIP_OPTIMAL_TOL   || 
            solstat == CPXMIP_TIME_LIM_FEAS)
        {
            CPXgetmipx(env, lp, x, 0, vars - 1);
            X2Seq(sol.Seq, x, n);
            

            status = CPXgetmipobjval(env, lp, &sol.Cost);
            TSP_ASSERT(DBG_LOW, status == 0, "Failed to access solution cost!");

            // Update the stuck counter
            stuck = Equal(sol.Cost, inst->BestSol.Cost) ? stuck + 1 : 0;
            
            Instance_UpdateSolution_Copy(inst, sol);
        
            for(int e = 0; e < vars; e++)
            {
                if(x[e] > 0.5)
                {
                    persistances[e]++;
                    totPersistance++;
                }
                else 
                {
                    totPersistance -= persistances[e];
                    persistances[e] = 0;
                }
            }
        }
        TSP_IFPLOTTING(else TSP_LOG(LOG_WARN, "Solution not found!"));
        
        status = CPXchgbds(env, lp, nnz, ind, sns, resetVal);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to reset bounds!");

        TSP_IFPLOTTING(PlotTour(inst->Coords, &inst->BestSol, &sol, n));
        TSP_IFPLOTTING(PlotCosts(inst->BestSol.Cost, sol.Cost));
    }

    free(x);
    free(ind);
    free(val);
    free(sns);
    free(resetVal);
    free(persistances);
    
    CallbackData_Destroy(&data);
    Solution_Destroy(&sol);
    CPXfreeprob(env, &lp);
    CPXcloseCPLEX(&env);

    return TSP_OK;
}
#else 

TSPError HardFixingRefine(Instance *)
{
    TSP_LOG(LOG_ERROR, "CPLEX functionalities cannot be used without license!");
    return TSP_NO_CPLEX;
}

#endif /* ifndef _NO_CPLEX */

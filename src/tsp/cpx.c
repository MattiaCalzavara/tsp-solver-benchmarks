#include "debug.h"
#include "tsp-internal.h"
#include "tsp.h"
#include "utilities.h"
#include <math.h>

#ifndef _NO_CPLEX

#include "cpx.h"

#include <concorde.h>
#include <pthread.h>

/* ------------------------------------- CALLBACK DATA --------------------------------- */


void CallbackData_Create(iCallbackData *data, Instance *inst, CallbackPatchFn patch, int threads, int relDepth)
{
    int n = inst->NodeCount;
    int vars = Edges(n);
    int maxnnz = n * (n - 1);

    int intArrSize = threads * n * sizeof(int);
    int dblArrSize = threads * n * sizeof(double);
    int chrArrSize = threads * n * sizeof(char);
    int intMatSize = threads * maxnnz * sizeof(int);
    int dblMatSize = threads * maxnnz * sizeof(double);

    data->Components = (int   *)malloc(intArrSize);
    data->Successors = (int   *)malloc(intArrSize);
    data->Xs         = (double*)malloc(vars * threads * sizeof(double));

    data->RMatBegs = (int   *)malloc(intArrSize);
    data->RMatInds = (int   *)malloc(intMatSize);
    data->RMatVals = (double*)malloc(dblMatSize);
    data->RHSs     = (double*)malloc(dblArrSize);
    data->Senses   = (char  *)malloc(chrArrSize);
    
    data->Elists  = (int   *)malloc(threads * 2 * vars * sizeof(int)); 
    data->Weights = (double*)malloc(threads *     vars * sizeof(double)); 

    data->Bitset = (BitsetChunk*)malloc(BITS_TO_CHUNKS(n) * threads * sizeof(BitsetChunk));

    TSP_ASSERT(DBG_ALWAYS, data->Components &&
                       data->Successors &&
                       data->Xs         && 
                       data->RMatBegs   &&
                       data->RMatInds   &&
                       data->RMatVals   &&
                       data->RHSs       &&
                       data->Senses     && 
                       data->Elists     && 
                       data->Weights    && 
                       data->Bitset,
                       "Out of memory!");
    TSP_LOG(LOG_INFO, "Successfully allocated per Bender's thread data, total=%zuMB.", (size_t)( intArrSize * 3 +
                                                                                        dblArrSize +
                                                                                        chrArrSize +
                                                                                        intMatSize +
                                                                                        dblMatSize +
                                                                                        threads * 2 * vars * sizeof(int) +
                                                                                        threads * 2 * vars * sizeof(double)) / (1 << 20));

    data->Instance    = inst;
    data->ThreadCount = threads;
    data->PatchFunc   = patch;
    data->MaxRelaxationDepth = relDepth;
}
void CallbackData_Destroy(iCallbackData *data)
{
    free(data->Components);
    free(data->Successors);
    free(data->Xs);

    free(data->RMatBegs);
    free(data->RMatInds);
    free(data->RMatVals);
    free(data->RHSs);
    free(data->Senses);

    free(data->Elists);
    free(data->Weights);
    free(data->Bitset);
}


/* --------------------------------------- CALLBACKS -------------------------------------- */

static int CPXPUBLIC iCallbackDriver(CPXCALLBACKCONTEXTptr context, CPXLONG contextid, void *userhandle);
static int iCandidateCallback(CPXCALLBACKCONTEXTptr context, iCallbackData *data);

/** when node is low depth, take the fractional values */
static int iRelaxationCallback(CPXCALLBACKCONTEXTptr context, iCallbackData *data);

/** calcualtes every possible patch between 2 cycles with the delta and join the lowest, until only one cycle exists */

int InitCPXProblem(CPXENVptr *envptr, CPXLPptr *lpptr, iCallbackData *data, Instance *inst, const Solution *initHeur, CallbackPatchFn patch, int logMode, int threads, int relDepth)
{
    int n = inst->NodeCount;
    int status = 0;
    CPXENVptr env = CPXopenCPLEX(&status);
    TSP_ASSERT(DBG_LOW, status == 0, "Failed to initialize CPLEX environment!");
    if(status != 0)
        return status;
    
    // Create the problem
    CPXLPptr lp = CPXcreateprob(env, &status, "TSP_Benders");
    TSP_ASSERT(DBG_LOW, status == 0, "Failed to initialize CPLEX linear problem!");
    if(status != 0)
        return status;
    TSP_ASSERT(DBG_ALWAYS, lp, "Could not create CPLEX problem.");

    CPXsetintparam(env, CPXPARAM_ScreenOutput, logMode);

    int maxThreads = GetMaxThreads();
    if(threads == -1)
        threads = maxThreads;
    threads = TSP_MIN(maxThreads, threads);
    CPXsetintparam(env, CPXPARAM_Threads, threads);

    CallbackData_Create(data, inst, patch, threads, relDepth);

    // Create variables: x_ij for i != j
    // We flatten the 2D matrix to 1D index
    int varCount = Edges(n);
    double *obj   = (double*)calloc(varCount, sizeof(double));
    double *lb    = (double*)calloc(varCount, sizeof(double));
    double *ub    = (double*)calloc(varCount, sizeof(double));
    char   *ctype = (char*)  calloc(varCount, sizeof(char));

    for (int i = 0; i < n; i++) 
    {
        for (int j = i + 1; j < n; j++) 
        {
            int e    = XPos(i, j, n);
            obj[e]   = Cost(inst, i, j);
            lb[e]    = 0.0;
            ub[e]    = 1.0;
            ctype[e] = 'B'; // Binary variable
        }
    }

    status = CPXnewcols(env, lp, varCount, obj, lb, ub, ctype, NULL);
    free(obj); 
    free(lb); 
    free(ub); 
    free(ctype);

    TSP_ASSERT(DBG_LOW, status == 0, "Failed to create CPLEX columns!");
    if(status != 0)
        return status;

    // 2. Add Degree Constraints
    int    *matind = (int*)   malloc(n * sizeof(int));
    double *matval = (double*)malloc(n * sizeof(double));
    TSP_ASSERT(DBG_ALWAYS, matind && matval, "Out of memory");

    for (int i = 0; i < n; i++) 
    {
        int nnz = 0;
        for (int j = 0; j < n; j++) 
        {
            if (i != j) 
            {
                matind[nnz] = XPos(i, j, n);
                matval[nnz] = 1.0;
                nnz++;
            }
        }
        double rhs = 2.0;
        char sense = 'E';
        int matbeg = 0;
        CPXaddrows(env, lp, 0, 1, nnz, &rhs, &sense, &matbeg, matind, matval, NULL, NULL);
    }

    free(matind); 
    free(matval);
    // 3. Set the callback function for Benders cuts
    status = CPXcallbacksetfunc(env, lp, CPX_CALLBACKCONTEXT_CANDIDATE | CPX_CALLBACKCONTEXT_RELAXATION, iCallbackDriver, data);
    TSP_ASSERT(DBG_LOW, status == 0, "Failed to set CPLEX candidate callback!");
    if(status != 0)
        return status;

    // Generic callbacks often require turning off some presolve/linearization features
    CPXsetintparam(env, CPXPARAM_Preprocessing_Presolve, CPX_ON);
    CPXsetintparam(env, CPXPARAM_MIP_Strategy_Search, CPX_MIPSEARCH_AUTO);

    // Set Time Limit
    double remainingTime = (double)(inst->TimeLimit - (time(NULL) - inst->StartTime));
    CPXsetdblparam(env, CPXPARAM_TimeLimit, (remainingTime > 0) ? remainingTime : 0.1);
    
    CPXsetintparam(env, CPXPARAM_Preprocessing_Reduce, CPX_PREREDUCE_PRIMALONLY);
    CPXsetintparam(env, CPXPARAM_Preprocessing_Linear, CPX_ON);
    //add heuristic solution as MIP Start
    if(initHeur)
    {
        int    *ind = (int    *)malloc(n * sizeof(int));
        double *val = (double *)malloc(n * sizeof(double));
        TSP_ASSERT(DBG_ALWAYS, ind && val, "Out of memory!");

        Seq2IndVal(ind, val, initHeur->Seq, n);
        // Register the MIP Start
        int beg = 0;
        int effort = CPX_MIPSTART_CHECKFEAS; // Tell CPLEX to check it and use it
        status = CPXaddmipstarts(env, lp, 1, n, &beg, ind, val, &effort, NULL);
        TSP_ASSERT(DBG_LOW, status == 0, "Error during CPLEX heuristic solution initialization!");

        free(ind);
        free(val);
    }

    *envptr = env;
    *lpptr  = lp;
    return status;
}
TSPError BendersSolve(Instance *inst, int maxRelaxationDepth, PatchMode patch)
{
    if((patch != PATCH_EXACT && patch != PATCH_QUICK))
        return TSP_INVALID_SOLVER_PARAMS;
    TSP_LOG(LOG_INFO, "Solving instance with CPLEX (Benders / Iterative SEC) with RelaxationDepth=%d Patch=%s", maxRelaxationDepth, patch == PATCH_EXACT ? "exact" : "quick");
    TSP_ASSERT(DBG_LOW, inst && inst->NodeCount, "Empty instance recieved!");

    int n = inst->NodeCount;
    CPXENVptr env;
    CPXLPptr lp;
    iCallbackData data;
    // heuristic solution for CPLEX
    Solution initHeur = SOLUTION_INITN(n);
    initHeur.Cost = ComputeNearestNeighbor(initHeur.Seq, Rand(&inst->Rand) % n, inst);
    
    Instance_UpdateSolution_Copy(inst, initHeur);
    if(initHeur.Cost == INFINITY)
    {
        Solution_Destroy(&initHeur);
        return TSP_TIME_LIMIT;
    }

    //initialize CPLEX problem with its parameters
    int logMode = LOG_LEVEL >= LOG_INFO ? CPX_ON : CPX_OFF;
    CallbackPatchFn patchFun = patch == PATCH_EXACT ? PatchSolutionExact : PatchSolutionQuick;

    int status = InitCPXProblem(&env, &lp, &data, inst, &initHeur, patchFun, logMode, inst->MaxThreads, maxRelaxationDepth);
    TSP_ASSERT(DBG_ALWAYS, status == 0, "Failed to initialize CPLEX problem!");
    
    // Initialize CPLEX environment, start the optimization and retrieve the solution
    status = CPXmipopt(env, lp);
    TSP_ASSERT(DBG_ALWAYS, status == 0, "Failed to solve CPLEX problem!");

    int solstat = CPXgetstat(env, lp);
    if (solstat == CPXMIP_OPTIMAL       ||  
        solstat == CPXMIP_OPTIMAL_TOL   || 
        solstat == CPXMIP_TIME_LIM_FEAS || 
        solstat == CPXMIP_NODE_LIM_FEAS) 
    {
        // Get the Objective Value
        double cost = INFINITY;
        status = CPXgetobjval(env, lp, &cost);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to retrieve objective function value!");

        // Get the Variable Values
        int vars = Edges(n);
        double *x = CallbackData_X(&data, 0, n);
        // get the solution values of variables 
        status = CPXgetx(env, lp, x, 0, vars - 1);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to retrieve x!");
        //convert the solution to sequence and update best solution if improved
        if (cost < inst->BestSol.Cost)
        {
            X2Seq(inst->BestSol.Seq, x, n);
            inst->BestSol.Cost = cost;
        }
    }
    else TSP_LOG(LOG_ERROR, "Failed to provide a solution!");

    TSP_IFPLOTTING(PlotTour(inst->Coords, &inst->BestSol, NULL, n));
    CallbackData_Destroy(&data);
    CPXfreeprob(env, &lp);
    CPXcloseCPLEX(&env);
    Solution_Destroy(&initHeur);

    return TSP_OK;
}
static int iCountTourComponents(int *comp, const int *succ, int n)
{
    for (int i = 0; i < n; i++)
        comp[i] = -1;
    int compCount = 0;

    for (int i = 0; i < n; i++)
    {
        if (comp[i] != -1)
            continue;

        int curr = i;
        while (comp[curr] == -1)
        {
            comp[curr] = compCount;
            curr = succ[curr];
        }
        compCount++;
    }
    return compCount;
}
int iCountFracComponents(int *comp, double *x, int n)
{
    for (int i = 0; i < n; i++)
        comp[i] = -1;
    int *stack = (int*)malloc(n * sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, stack, "Out of memory!");

    int compCount = 0;
    for (int start = 0; start < n; start++)
    {
        if(comp[start] != -1)
            continue;

        comp[start] = compCount;
        stack[0] = start;  // Insert node 0
        int sp = 1;    // Stack pointer
        while(sp > 0)  // Not empty 
        {
            // Pop
            int i = stack[--sp];

            for (int j = 0; j < n; j++) 
            {
                if(comp[j] != -1 || LowerThanOrEqual(x[XPos(i, j, n)], 0)) // Dont push already visited nodes or not connected nodes
                    continue;

                // Push
                stack[sp++] = j;
                comp[j] = compCount;
            }
        }

        compCount++;
    }
    
    free(stack);
    return compCount;
}
static int CPXPUBLIC iCallbackDriver(CPXCALLBACKCONTEXTptr context, CPXLONG contextid, void *userhandle) 
{
    switch(contextid)
    {
    case CPX_CALLBACKCONTEXT_CANDIDATE: 
        return iCandidateCallback(context, (iCallbackData*)userhandle);
    case CPX_CALLBACKCONTEXT_RELAXATION:
        return iRelaxationCallback(context, (iCallbackData*)userhandle);
    default:
        return 0;
    }
}
/** 
 *  @brief Intercepts integer-feasible solutions found by CPLEX to check for subtours.
 * 
 * This callback is triggered whenever CPLEX finds a candidate integer solution. It checks if the 
 * solution forms a single Hamiltonian cycle. If disconnected components (subtours) are detected, 
 * the solution is rejected, and Subtour Elimination Constraints (SECs) are added for each component.
 * A patching heuristic is then applied to repair the solution and provide CPLEX with a new valid upper bound.
 * 
 * 
*/
static int iCandidateCallback(CPXCALLBACKCONTEXTptr context, iCallbackData *data) 
{
    Instance *inst = data->Instance;
    int n = inst->NodeCount;
    int varCount = Edges(n);
    int status = 0;
    int threadID = -1;
    
    status = CPXcallbackgetinfoint(context, CPXCALLBACKINFO_THREADID, &threadID);
    TSP_ASSERT(DBG_LOW, status == 0, "Failed to get thread ID inside callback!");
    TSP_ASSERT(DBG_LOW, threadID != -1, "Invalid thread ID!");

    double cost;
    double *x    = CallbackData_X(data, threadID, n); 
    int    *succ = CallbackData_Successor(data, threadID, n);
    int    *comp = CallbackData_Component(data, threadID, n);

    // Fetch the candidate solution CPLEX is considering
    status = CPXcallbackgetcandidatepoint(context, x, 0, varCount - 1, &cost);
    if (status != 0) 
    {
        TSP_LOG(LOG_ERROR, "Failed to get candidate point in callback.");
        return status;
    }
    //convert the solution to successor
    X2Succ(succ, x, n);
    int compCount = iCountTourComponents(comp, succ, n);

    // If Subtours Found, Reject and Add ALL Cuts at Once
    if (compCount > 1) 
    {
        // Allocate CPLEX flat arrays for the batch rejection
        // Add one cut per subtour
        int    *rmatbeg = CallbackData_RMatBeg(data, threadID, n);
        int    *rmatind = CallbackData_RMatInd(data, threadID, n);
        double *rmatval = CallbackData_RMatVal(data, threadID, n);
        double *rhs     = CallbackData_RHS(data, threadID, n);
        char   *sense   = CallbackData_Sense(data, threadID, n);

        int currentNNZ = 0;
        for (int c = 0; c < compCount; c++) 
        {
            rmatbeg[c] = currentNNZ;
            rhs[c] = 2.0;
            sense[c] = 'G'; // sum >= 1

            for (int i = 0; i < n; i++) 
            {
                if (comp[i] == c) 
                {
                    for (int j = 0; j < n; j++) 
                    {
                        if (comp[j] != c) 
                        {
                            rmatind[currentNNZ] = XPos(i, j, n);
                            rmatval[currentNNZ] = 1.0;
                            currentNNZ++;
                        }
                    }
                }
            }
        }

        // Reject the solution and provide ALL violations
        status = CPXcallbackrejectcandidate(context, compCount, currentNNZ, rhs, sense, rmatbeg, rmatind, rmatval);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to reject candidate in callback!");

        // post the patched heuristics 
        data->PatchFunc(succ, &cost, data, threadID);

        int *ind = rmatind;
        for (int i = 0; i < varCount; i++) 
        {
            ind[i] = i;
            x[i] = 0.0;
        }
        for (int i = 0; i < n; i++) 
        {
            int j = succ[i];
            x[XPos(i, j, n)] = 1.0;       // The edge is selected
        }

        // Post the solution to CPLEX
        status = CPXcallbackpostheursoln(context, varCount, ind, x, cost, CPXCALLBACKSOLUTION_CHECKFEAS);
        TSP_ASSERT(DBG_LOW, status == 0, "Failed to post heuristic solution to CPLEX.");

        TSP_IFPLOTTING(
            static pthread_mutex_t mutex = PTHREAD_MUTEX_INITIALIZER;

            Solution sol = SOLUTION_INITN(n);
            Succ2Seq(sol.Seq, succ, n);
            sol.Cost = cost;
        
            pthread_mutex_lock(&mutex);
            PlotTour(inst->Coords, &inst->BestSol, &sol, n);
            pthread_mutex_unlock(&mutex);

            Solution_Destroy(&sol);
        )
    }

    return status;
}

// Structure to pass CPLEX context into the Concorde cut receiver
typedef struct 
{
    CPXCALLBACKCONTEXTptr Context;
    iCallbackData *Data;
    int ThreadID;
    int NodeCount;
} iCutData;

/**
 * @brief Receives violated cuts identified by the Concorde library and adds them to CPLEX.
 * 
 * This function serves as a callback for the Concorde `CCcut_violated_cuts` routine. 
 * When Concorde finds a subset of nodes with an outgoing capacity strictly less than 2, 
 * this receiver translates the subset into a CPLEX linear constraint (User Cut) and adds it to the LP model.
 * 
 * @param val The capacity of the violated cut found by Concorde.
 * @param cutcount The number of nodes in the isolated subset.
 * @param cut Array containing the indices of the nodes in the subset.
 * @param userhandle Pointer to the custom data structure (`iCutData`) containing the CPLEX context.
 * @return 0 on success, or a non-zero CPLEX error status.
 */
static int iConcordeCutReceiver(double val, int cutcount, int *cut, void *userhandle)
{
    (void)val;
    iCutData *passer = (iCutData *)userhandle;
    int n = passer->NodeCount;
    
    // A bitset to quickly check if a node is in the cut set S
    Bitset inCut = CallbackData_Bitset(passer->Data, passer->ThreadID, n);
    Bitset_ClearAll(inCut, n);
    for (int i = 0; i < cutcount; i++)
        Bitset_Set(inCut, cut[i]);
    
    // CPLEX arrays
    int    *rmatind = CallbackData_RMatInd(passer->Data, passer->ThreadID, n);
    double *rmatval = CallbackData_RMatVal(passer->Data, passer->ThreadID, n);
    int currentNNZ = 0;
    
    for (int i = 0; i < n; i++) 
    {
        if (!Bitset_Get(inCut, i)) 
            continue;
        for (int j = 0; j < n; j++)
        {
            if (Bitset_Get(inCut, j))
                continue;
            rmatind[currentNNZ] = XPos(i, j, n);
            rmatval[currentNNZ] = 1.0;
            currentNNZ++;
        }
    }
    
    // Add the cut to the LP relaxation
    double rhs = 2.0;      // At least 1 edge must leave the set S
    char sense = 'G';      // Greater than or equal
    int rmatbeg = 0;
    int purgeable = CPX_USECUT_PURGE; // Allow CPLEX to drop the cut later if it becomes inactive
    int local = 0;                    // 0 = globally valid cut
 
    return CPXcallbackaddusercuts(passer->Context, 1, currentNNZ, &rhs, &sense, &rmatbeg, rmatind, rmatval, &purgeable, &local);
}

/**
 * @brief Intercepts fractional solutions at early nodes of the Branch-and-Bound tree to separate fractional cuts.
 * 
 * This callback extracts fractional edge selections from the LP relaxation at low depths (<= 2). 
 * It formats the graph and passes it to the Concorde library to find violated subtour elimination 
 * constraints. If violated cuts are found, they are injected into CPLEX to strengthen the lower bound.
 * 
 * @param context The CPLEX callback context.
 * @param data Pointer to the custom callback data containing instance info and preallocated arrays.
 * @return 0 on success, or a non-zero CPLEX error status.
 */
static int iRelaxationCallback(CPXCALLBACKCONTEXTptr context, iCallbackData *data)
{
    int depth = 0;
    CPXcallbackgetinfoint(context, CPXCALLBACKINFO_NODEDEPTH, &depth);
    if(depth > data->MaxRelaxationDepth)
        return 0;
    
    Instance *inst = data->Instance;
    int n = inst->NodeCount;
    int varCount = Edges(n);
    int status = 0;
    double objval;
    
    int threadID = 0;
    CPXcallbackgetinfoint(context, CPXCALLBACKINFO_THREADID, &threadID);
    
    // Get the fractional solution from CPLEX
    double *x = CallbackData_X(data, threadID, n);
    status = CPXcallbackgetrelaxationpoint(context, x, 0, varCount - 1, &objval);
    if (status != 0)
        return 0; // If we can't get the point

    // Convert CPLEX directed 1D array to Concorde's undirected edge list
    // We only pass edges with a fractional value > epsilon to save Concorde processing time
    int    *edges     = CallbackData_EdgeLists(data, threadID, varCount);
    double *weights   = CallbackData_Weights(data, threadID, varCount);
    int     edgeCount = 0;

    for (int i = 0; i < n; i++) {
        for (int j = i + 1; j < n; j++) {
            // Combine directed edges into undirected capacity
            double capacity = x[XPos(i, j, n)];
            if (capacity > EPSILON) {
                edges[edgeCount * 2 + 0] = i;
                edges[edgeCount * 2 + 1] = j;
                weights[edgeCount]       = capacity;
                edgeCount++;
            }
        }
    }

    // Concorde needs at least 3 edges 
    if (edgeCount < 3) 
        return 0;
    
    // Check whether the graph is already disconnected.
    int   *comp    = CallbackData_Component(data, threadID, n);    
    int compCount = iCountFracComponents(comp, x, n);
    if(compCount > 1)
    {
        for (int c = 0; c < compCount; c++) 
        {
            // Set up CPLEX arrays for the cut
            int currentNNZ = 0;
            int *rmatind = CallbackData_RMatInd(data, threadID, n);
            double *rmatval = CallbackData_RMatVal(data, threadID, n);
            
            for (int i = 0; i < n; i++) {
                if (comp[i] != c) 
                    continue;
                
                for (int j = 0; j < n; j++) {
                    if (comp[j] == c) 
                        continue;
                    
                    rmatind[currentNNZ] = XPos(i, j, n);
                    rmatval[currentNNZ] = 1.0;
                    currentNNZ++;
                }
            }
            
            // Add cut: sum of outgoing edges >= 2.0
            double rhs = 2.0;
            char sense = 'G';
            int rmatbeg = 0;
            int purgeable = CPX_USECUT_PURGE;
            int local = 0;
            
            CPXcallbackaddusercuts(context, 1, currentNNZ, &rhs, &sense, &rmatbeg, rmatind, rmatval, &purgeable, &local);
        }
        return 0; // Skip concorde
    }
    
    // Set up Concorde Callback data
    iCutData passer = {
        context,
        data,
        threadID,
        n,
    };
    
    // Run Concorde's Cut Finding Algorithm
    status = CCcut_violated_cuts(n, edgeCount, edges, weights, 2.0 - EPSILON, iConcordeCutReceiver, &passer);
    TSP_ASSERT(DBG_LOW, status == 0, "Concorde failed to execute cut separation properly. [status=%d]", status);

    return status;
}


/* ------------------------------------------ PATCHING HEURISTICS ---------------------------------------------- */


/**
 * @brief Repairs a multi-component integer solution into a single Hamiltonian cycle (Exact approach).
 * 
 * Iteratively finds the cheapest possible edge-exchange (minimum delta cost) between any two distinct 
 * connected components and merges them. The process continues until only one component remains.
 * 
 * @param succ Array of successors representing the current disjoint cycles. Modified in-place to form a single cycle.
 * @param cost Pointer to the cost of the solution. Updated in-place with the added delta costs.
 * @param data Pointer to the custom callback data containing instance info.
 * @param threadID The ID of the current thread to safely access preallocated workspace.
 */
void PatchSolutionExact(int *succ, double *cost, iCallbackData *data, int threadID)
{
    Instance *inst = data->Instance;
    int n = inst->NodeCount;
    int *comp = CallbackData_Component(data, threadID, n);

    bool isHamiltonian = false;
    while (!isHamiltonian) 
    {
        int compCount = iCountTourComponents(comp, succ, n);

        if (compCount > 1)
        {
            // Find the Optimal Patch
            double minDelta = INFINITY; // Initialize to a large number
            int bestI = -1;
            int bestJ = -1;

            for (int i = 0; i < n; i++)
            {
                for (int j = 0; j < n; j++)
                {
                    if (comp[i] == comp[j])
                        continue;
                    int iPrime = succ[i];
                    int jPrime = succ[j];

                    // Delta = (c_ij' + c_ji') - (c_ii' + c_jj')
                    double delta = (Cost(inst, i, jPrime) + Cost(inst, j, iPrime)) -
                        (Cost(inst, i, iPrime) + Cost(inst, j, jPrime));
                    if (delta < minDelta)
                    {
                        minDelta = delta;
                        bestI = i;
                        bestJ = j;
                    }
                }
            }
            TSP_ASSERT(DBG_LOW, bestI != -1 && bestJ != -1, "Error finding best delta");

            // Apply the Patch
            int i = bestI;
            int j = bestJ;
            int iPrime = succ[i];
            int jPrime = succ[j];

            // Check if it can switch connections
            double switchDelta = (Cost(inst, i, j) + Cost(inst, iPrime, jPrime)) - 
                               (Cost(inst, i, iPrime) + Cost(inst, j, jPrime));
            if(switchDelta < minDelta)
            {
                int p = succ[jPrime];

                succ[i] = j;
                succ[jPrime] = iPrime;
                *cost += switchDelta;
                
                // Switch 
                int prev = jPrime;
                while(prev != j)
                {
                    int next = succ[p];
                    succ[p] = prev;
                    
                    prev = p;
                    p = next;
                }
            }
            else 
            {
                // update
                succ[i] = jPrime;
                succ[j] = iPrime;
                *cost += minDelta;
            }
        }
        else isHamiltonian = true;
    }

    // Check tour 
    TSP_ASSERT(DBG_HIGH, AssertTour_Succ(succ, *cost, inst), "Failed to patch tour!");
}

/**
 * @brief Repairs a multi-component integer solution into a single Hamiltonian cycle (Quick/Greedy approach).
 * 
 * Fast patching heuristic that linearly scans the nodes. Upon detecting a closed cycle (subtour) before 
 * visiting all nodes, it greedily breaks the cycle and attaches it to the first unvisited node found, 
 * updating the tour cost accordingly. Used to provide fast upper bounds during the matheuristic refinement.
 * 
 * @param succ Array of successors representing the current disjoint cycles. Modified in-place to form a single cycle.
 * @param cost Pointer to the cost of the solution. Updated in-place with the added delta costs.
 * @param data Pointer to the custom callback data containing instance info.
 * @param threadID The ID of the current thread to safely access preallocated workspace.
 */
void PatchSolutionQuick(int *succ, double *cost, iCallbackData *data, int threadID)
{
    Instance *inst = data->Instance;
    int n = inst->NodeCount;

    Bitset visited = CallbackData_Bitset(data, threadID, n);
    Bitset_ClearAll(visited, n);
    int i     = succ[0];
    int pivot = 0;
    for(int p = 1; p < n; p++)
    {
        Bitset_Set(visited, i);
        int j = succ[i];

        if(j == pivot) // cycle detected 
        {
            int k = 1;
            while (k < n && Bitset_Get(visited, k)) 
                k++;
            
            // connect to new component  
            if(k >= n) // set to start node
                k = 0;

            double delta = Cost(inst, i, k) - Cost(inst, i ,j);
            *cost += delta;
            succ[i] = k;    
            pivot = k;
        }
        
        i = succ[i];
    }

    // Check tour 
    TSP_ASSERT(DBG_HIGH, AssertTour_Succ(succ, *cost, inst), "Failed to patch tour!");
}
#else 

TSPError BendersSolve(Instance *inst, int maxRelaxationDepth, PatchMode patch)
{
    TSP_LOG(LOG_ERROR, "CPLEX functionalities are not available without license!");
    return TSP_NO_CPLEX;
}

#endif // _NO_CPLEX

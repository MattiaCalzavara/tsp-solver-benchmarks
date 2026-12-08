#pragma once
#ifndef _NO_CPLEX

#include "utilities.h"
#include <ilcplex/cplex.h>

struct _CallbackData;
typedef void(*CallbackPatchFn)(int*, double*, struct _CallbackData*, int);

typedef struct _CallbackData
{
    int    *Components;
    int    *Successors;
    double *Xs;

    int    *RMatBegs;
    int    *RMatInds;
    double *RMatVals;
    double *RHSs;
    char   *Senses;

    Bitset  Bitset;
    int    *Elists;
    double *Weights;

    Instance *Instance;
    CallbackPatchFn PatchFunc;
    int ThreadCount;
    int MaxRelaxationDepth;
} iCallbackData;



static inline int    *CallbackData_Component(iCallbackData *data, int thread, int n) { return data->Components + thread * n; }
static inline int    *CallbackData_Successor(iCallbackData *data, int thread, int n) { return data->Successors + thread * n; }
static inline int    *CallbackData_RMatBeg  (iCallbackData *data, int thread, int n) { return data->RMatBegs   + thread * n; }
static inline double *CallbackData_RHS      (iCallbackData *data, int thread, int n) { return data->RHSs       + thread * n; }
static inline char   *CallbackData_Sense    (iCallbackData *data, int thread, int n) { return data->Senses     + thread * n; }

static inline int    *CallbackData_RMatInd  (iCallbackData *data, int thread, int n) { return data->RMatInds   + thread * n * (n - 1); }
static inline double *CallbackData_RMatVal  (iCallbackData *data, int thread, int n) { return data->RMatVals   + thread * n * (n - 1); }
static inline double *CallbackData_X        (iCallbackData *data, int thread, int n) { return data->Xs         + thread * Edges(n); }

static inline int    *CallbackData_EdgeLists (iCallbackData *data, int thread, int edges) { return data->Elists  + thread * 2 * edges; }
static inline double *CallbackData_Weights(iCallbackData *data, int thread, int edges) { return data->Weights + thread * edges; }

static inline Bitset CallbackData_Bitset(iCallbackData *data, int thread, int n) { return data->Bitset + thread * BITS_TO_CHUNKS(n); }

void CallbackData_Create(iCallbackData *data, Instance *inst, CallbackPatchFn patch, int threads, int relDepth);
void CallbackData_Destroy(iCallbackData *data);


int InitCPXProblem(CPXENVptr *envptr, CPXLPptr *lpptr, iCallbackData *data, Instance *inst, const Solution *initHeur, CallbackPatchFn patch, int logMode, int threads, int relDepth);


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
void PatchSolutionExact(int *succ, double *cost, iCallbackData *data, int threadID);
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
void PatchSolutionQuick(int *succ, double *cost, iCallbackData *data, int threadID);

#endif // !_NO_CPLEX

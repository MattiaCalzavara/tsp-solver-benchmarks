#include "tsp-internal.h"
#include "debug.h"
#include "tsp.h"

/* ------------------------------------------- TABU TRACKER ------------------------------------------------ */ 

typedef struct 
{
    int *Trackers; // Keeps track of the iteration when a node entered the queue.
    int Nodes;
} iTabuTracker;

static inline void iTabuTracker_Create(iTabuTracker *tabu, int n)
{
    int *trackers = (int*) calloc(n, sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, trackers, "Out of memory!");

    tabu->Trackers = trackers;
    tabu->Nodes    = n;
}
static inline void iTabuTracker_Destroy(iTabuTracker *tabu) { free(tabu->Trackers); }

static inline void iTabuTracker_MakeTabu(const iTabuTracker *tabu, int i, int iter) 
{ 
    TSP_ASSERT(DBG_LOW, i < tabu->Nodes, "TabuMap: Index out of bound [i=%d, n=%d]", i, tabu->Nodes);
    tabu->Trackers[i] = iter; 
}
static inline bool iTabuTracker_IsTabu(const iTabuTracker *tabu, int i, int iter, int tenure) 
{
    TSP_ASSERT(DBG_LOW, i < tabu->Nodes, "TabuMap: Index out of bound [i=%d, n=%d]", i, tabu->Nodes);
    return (iter - tabu->Trackers[i]) < tenure; 
}


/* ------------------------------------------ TABU SEARCH ------------------------------------------------ */


typedef int (*TabuThresholdFunc)(int currTenure, int minTenure, int maxTenure, int period, int *growphase, bool isNewBest);
static double iBestTabuMove(const Instance *inst, const iTabuTracker *tabus, Solution *sol, int *pa, int *pb, int iteration, int tenure)
{
    int  n   = inst->NodeCount;
    int *seq = sol->Seq;
    double bestDelta = INFINITY;

    for(int pi = 0; pi < n - 1; pi++)
    {
        int piSucc = pi + 1;
        for(int pj = piSucc + 1; pj < n; pj++)
        {
            int pjSucc = (pj + 1) % n;
            
            int i     = seq[pi];
            int j     = seq[pj];
            int iSucc = seq[piSucc];
            int jSucc = seq[pjSucc];

            double delta = 
                (Cost(inst, i, j) + Cost(inst, iSucc, jSucc)) -
                (Cost(inst, i, iSucc) + Cost(inst, j, jSucc));

            // 1. BUG RISOLTO: Controlliamo se i nodi effettivi dell'arco sono bannati
            bool isTabu = iTabuTracker_IsTabu(tabus, i, iteration, tenure) || iTabuTracker_IsTabu(tabus, iSucc, iteration, tenure);
            if(delta < bestDelta && !isTabu)
            {
                bestDelta = delta;
                *pa = pi;
                *pb = pj;
            }
        }
    }
    return bestDelta;
}

int iGetThreshold_Fixed(int, int, int maxTenure, int, int*, bool) { return maxTenure; }

int iGetThreshold_Steps(int, int minTenure, int maxTenure, int period, int *growphase, bool) 
{
    if (period > 0)
        *growphase = (*growphase + 1) % period;
    
    return *growphase ? maxTenure : minTenure;
}

int iGetThreshold_ZigZag(int currTenure, int minTenure, int maxTenure, int, int *growphase, bool) 
{
    if (*growphase == 0 && currTenure >= maxTenure)
        *growphase = 1;
    else if (*growphase == 1 && currTenure <= minTenure)
        *growphase = 0;

    return *growphase ? minTenure - 1 : currTenure + 1;
}

int iGetThreshold_Intensification(int currTenure, int, int maxTenure, int, int*, bool isNewBest) 
{
    return isNewBest ? 0 : TSP_MIN(currTenure + 1, maxTenure); // if new best is found empty the tabus
}

TSPError ImproveTabuSearch(Instance *inst, Solution *sol, TabuSearchMode mode, float minTenureRatio, float maxTenureRatio, int period)
{
    if(minTenureRatio < 0 || maxTenureRatio < 0 || minTenureRatio > 1 || maxTenureRatio > 1 || minTenureRatio > maxTenureRatio)
        return TSP_INVALID_REFINEMENT_PARAMS;
    
    int n = inst->NodeCount;
    int maxTenure = maxTenureRatio * n / 4; // Max is n / 4 to avoid having all nodes tabu
    int minTenure = minTenureRatio * n / 4;

    //iTabuQueue tabus;
    iTabuTracker tabus;
    iTabuTracker_Create(&tabus, n);
    
    Solution currentSol = SOLUTION_INITN(n);
    Solution_Copy(&currentSol, sol, n);
    int growphase = 0;

    
    TabuThresholdFunc getTenure = NULL;
    switch (mode) 
    {
    case TABUSEARCH_FIXED:           getTenure = iGetThreshold_Fixed; break;
    case TABUSEARCH_STEPS:           getTenure = iGetThreshold_Steps; break;
    case TABUSEARCH_ZIGZAG:          getTenure = iGetThreshold_ZigZag; break;
    case TABUSEARCH_INTENSIFICATION: getTenure = iGetThreshold_Intensification; break;
    default:
        TSP_ASSERT(DBG_LOW, false, "Invalid Tabu Search mode!");
    }
    
    int tenure = getTenure(0, minTenure, maxTenure, period, &growphase, false);
    int iteration = tenure; // avoid initial full-tabus
    while (!TimeLimitExceeded(inst))
    {
        int pa, pb;
        double delta = iBestTabuMove(inst, &tabus, &currentSol, &pa, &pb, iteration, tenure);
        
        TSP_ASSERT(DBG_LOW, delta != INFINITY, "Tabu Search could not find any delta, tabu tenure too large!");
        
        int i = currentSol.Seq[pa];
        int j = currentSol.Seq[pb];
            
        Apply2OPTMove(&currentSol, pa, pb, delta);
        
        // Push solo i 2 nodi estremi del segmento invertito
        iTabuTracker_MakeTabu(&tabus, i, iteration);
        iTabuTracker_MakeTabu(&tabus, j, iteration);
    
        // Controlliamo se abbiamo trovato un nuovo record globale
        bool isNewBest = LowerThan(currentSol.Cost, sol->Cost);

        // Callback
        tenure = getTenure(tenure, minTenure, maxTenure, period, &growphase, isNewBest);
        
        //update global best if improved
        if (isNewBest)
        {
            Solution_Copy(sol, &currentSol, n);
            Instance_UpdateSolution_Copy(inst, currentSol);
        }
        
        iteration++;
        TSP_IFPLOTTING(PlotTour(inst->Coords, &inst->BestSol, &currentSol, inst->NodeCount));
        TSP_IFPLOTTING(PlotCosts(inst->BestSol.Cost, currentSol.Cost));
    }

    Solution_Destroy(&currentSol);
    iTabuTracker_Destroy(&tabus);
    return TSP_OK;
}

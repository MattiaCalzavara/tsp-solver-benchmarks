#include "tsp-internal.h"
#include "debug.h"
#include "tsp.h"
#include "utilities.h"
#include <math.h>

TSPError VariableNeighborhoodSearch(Instance *inst, Solution *sol, VNSKicktMode kickType, float cmin, float cmax)
{
    if(cmin <= 0 || cmax < cmin || cmax <= 0)
        return TSP_INVALID_REFINEMENT_PARAMS;

    TSP_LOG(LOG_INFO, "Applying Variable Neighborhood Search with mode=%s, cmin=%f, cmax=%f", kickType == KICK_2OPT ? "2opt" : "3opt", cmin, cmax);
    TSP_ASSERT(DBG_LOW, inst != NULL, "Null instance!");

    int n = inst->NodeCount;
    int deltaK = TSP_MAX(1, (int)(n * .01f));
    int maxK   = TSP_MAX(1, (int)(cmax * sqrtf((float)n))); // k can't be higher than maxK
    int minK   = TSP_MAX(1, (int)(cmin * sqrtf((float)n))); // k can't be lower than minK
    int k = 1;
    int phase  = 1; // Ascending (+1), Descending (-1)

    //first step
    Improve2OPT(inst, sol);

    void(*kickFN)(const Instance*,Solution*, unsigned int*) = NULL;
    TSP_ASSERT(DBG_LOW, kickType == KICK_2OPT || kickType == KICK_3OPT, "Invalid kick mode! [mode=%d]", kickType);
    if     (kickType == KICK_2OPT) kickFN = Kick2opt;
    else if(kickType == KICK_3OPT) kickFN = Kick3opt;
    
    Solution currentSol = SOLUTION_INITN(n);
    Solution_Copy(&currentSol, sol, n);
    while(!TimeLimitExceeded(inst))
    {
        Solution_Copy(&currentSol, sol, n);
        for(int i = 0; i < k; i++)
            kickFN(inst, &currentSol, &inst->Rand);

        TSP_ASSERT(DBG_MID, AssertTour(currentSol,inst), "Failed to validate kicked tour!");
        Improve2OPT(inst, &currentSol);
        
        // Update the number of kicks
        if(LowerThan(currentSol.Cost, sol->Cost))
        {
            Solution_Copy(sol, &currentSol, n);
            k = deltaK; // Reset k to deltaK after a successful improvement
        }
        else 
        {
            k = TSP_CLAMP(k + phase * deltaK, minK, maxK);
            if     (k == maxK) phase = -1;
            else if(k == minK) phase = +1;
        }

        Instance_UpdateSolution_Copy(inst, currentSol);

        TSP_IFPLOTTING(if(!TimeLimitExceeded(inst)) { // Avoid spikes at the last iteration
            PlotTour(inst->Coords, &inst->BestSol, &currentSol, inst->NodeCount);
            PlotCosts(inst->BestSol.Cost, currentSol.Cost);
        });
    }
    Solution_Destroy(&currentSol);
    return TSP_OK;
}

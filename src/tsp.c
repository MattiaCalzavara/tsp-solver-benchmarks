#include "tsp.h"
#include "tsp-internal.h"
#include "debug.h"
#include "utilities.h"

/* ------------------------------------- MAIN SOLVER ----------------------------------- */

TSPError Solve(Instance *inst)
{
    if(inst->InputFile)
    {
        TSPError parseErr = Instance_ParseTSPFile(inst);
        if(parseErr)
            return parseErr;
    }

    TSPError error = TSP_OK;
    switch(inst->Solver.Type)
    {
    case SOLVER_NEAREST_NEIGHBOR:
        error = NearestNeighborSolve(inst); 
        break;
    case SOLVER_MULTISTART_NEAREST_NEIGHBOR:
        error = MultistartNearestNeighborSolve(inst); 
        break;
    case SOLVER_GENETIC:
        error = GeneticSolve(inst, 
                        inst->Solver.Genetic.GroupCount, 
                        inst->Solver.Genetic.GroupSize, 
                        inst->Solver.Genetic.Generations);
        break;
    case SOLVER_EXTRA_MILAGE:
        error = ExtraMileageSolve(inst, inst->Solver.ExtraMilageInit); 
        break;
    case SOLVER_KGRASP:
        error = KGRASPSolve(inst, inst->Solver.Grasp.K, inst->Solver.Grasp.Prob, inst->Solver.Grasp.MaxIterations); 
        break;
    case SOLVER_AGRASP:
        error = AlphaGRASPSolve(inst, inst->Solver.Grasp.Alpha, inst->Solver.Grasp.MaxIterations);
        break;
    case SOLVER_BENDER:
        error = BendersSolve(inst, inst->Solver.Bender.MaxRelaxationDepth, inst->Solver.Bender.PatchMode); 
        break;
    default:
        TSP_LOG(LOG_ERROR, "Invalid solver mode! [mode=%d]", inst->Refinement.Type);
        return TSP_INVALID_SOLVER_MODE;
    }
    if(error != TSP_OK)
        return error;

    TSP_ASSERT(DBG_LOW, AssertTour(inst->BestSol, inst), "Failed to validate tour!");
    switch (inst->Refinement.Type) 
    {
    case REFINEMENT_NONE:
        break;
    case REFINEMENT_VNS:
        error = VariableNeighborhoodSearch(inst, &inst->BestSol, inst->Refinement.VNS.KickType,
                                                                 inst->Refinement.VNS.CMin,
                                                                 inst->Refinement.VNS.CMax);
        break;
    case REFINEMENT_TABU_SEARCH:
        error = ImproveTabuSearch(inst, &inst->BestSol, inst->Refinement.TabuSearch.Mode, 
                                                inst->Refinement.TabuSearch.MinTenure, 
                                                inst->Refinement.TabuSearch.MaxTenure, 
                                                inst->Refinement.TabuSearch.Period);
        break;
    case REFINEMENT_HARD_FIX:
        error = HardFixingRefine(inst);
        break;
    case REFINEMENT_LOCAL_BRANCH:
        error = LocalBranchRefine(inst, inst->Refinement.LocalBranch.K, inst->Refinement.LocalBranch.Steps);
        break;
    default:
        TSP_LOG(LOG_ERROR, "Invalid refinement mode! [mode=%d]", inst->Refinement.Type);
        return TSP_INVALID_REFINEMENT_MODE;
    }

    return error;
}


// Visit nodes in sequential order
void InitSolution(Instance *inst)
{
    TSP_ASSERT(DBG_LOW, inst, "Null instance");
    
    // Allocate memory for the permutations array
    Solution sol;
    sol.Seq  = (int *)malloc(inst->NodeCount * sizeof(int));
    sol.Cost = 0.0;
    int n = inst->NodeCount;
    
    TSP_ASSERT(DBG_ALWAYS, sol.Seq, "Out of memory");
    
    // Visit nodes in sequential order (0, 1, 2, 3...) and compute initial cost
    for (int i = 0; i < n; i++)
        sol.Seq[i] = i;
    
    int j = sol.Seq[inst->NodeCount - 1];
    for (int i = 0; i < n; i++)
    {
        sol.Cost += Cost(inst, i, j);
        j = i;
    }

    Instance_UpdateSolution_Move(inst, &sol);
    Solution_Destroy(&sol);
}




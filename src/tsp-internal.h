#pragma once 

#include "tsp.h"


/* --------------------------- INTERNAL INSTANCE METHODS ----------------------------------- */


/** Creates the coordinates buffer randomly based on the instance seed. */
void Instance_CreateRandomCoords(Instance *inst, double maxCoord);
/** Frees the instance buffers and resets the members. */
void Instance_Clear(Instance *inst);
/** Frees the best solution buffer and resets it. */
void Instance_ClearBestSolution(Instance *inst);
/**
 * Updates the current best solution if and only if the current solution has lower cost.
 * @param inst The instance.
 * @param sol The current solution we are trying to set. This function will move the solution sequence to the instance best solution buffer.
 * @returns True if the solution was updated, false if the solution was not better.
 */ 
bool Instance_UpdateSolution_Move(Instance *inst, Solution *sol);

/**
 * Updates the current best solution if and only if the current solution has lower cost.
 * @param inst The instance.
 * @param sol The current solution we are trying to set. This function will make a copy of the solution sequence.
 * @returns True if the solution was updated, false if the solution was not better.
 */
bool Instance_UpdateSolution_Copy(Instance *inst, Solution sol);

/** Parses a the TSP file present in the instance and retrieves the point coordinates.*/ 
TSPError Instance_ParseTSPFile(Instance *inst);


/* ------------------------- INTERNAL SOLVE METHODS --------------------------- */ 


/**
 * Solves the instance by returning the natural sequence. O(n).
 * @param inst The program instance.
 * @returns The natural sequence (0, 1, ..., n - 1).
 */ 
void InitSolution(Instance *inst);
/**
 * Solves the instance problem using the Nearest Neighbor method.
 * @param inst The program instance.
 * @returns The solution to the problem.
 */ 
TSPError NearestNeighborSolve(Instance *inst);
/**
 * Solves the instance problem using the Multistaet Nearest Neighbour method.
 * @param inst The program instance.
 * @returns The solution to the problem.
 */ 
TSPError MultistartNearestNeighborSolve(Instance *inst);
/**
 * Solves the instance problem using the Extra Milage method.
 * @param inst The program instance.
 * @param mode The initialization mode.
 */ 
TSPError ExtraMileageSolve(Instance *inst, ExtraMileageInitMode mode);
/**
 * Solves the problem using the Greedy Randomized Adaptive Search Procedure (GRASP).
 * @param inst The program instance.
 * @param alpha The weight applied to the cost function in the greedy move.
 * @param maxIterations The muximum number of tour construction that can be made.
 */ 
TSPError AlphaGRASPSolve(Instance *inst, double alpha, int maxIterations);
/**
 * Solves the problem using the Greedy Randomized Adaptive Search Procedure (GRASP).
 * @param inst The program instance.
 * @param k The maximum number of position away from the closest point that the algorithm can choose.
 */ 
TSPError KGRASPSolve(Instance *inst, int k, float p, int maxIterations);
/**
 * Solves the problem using the Genetic Algorithm.
 * @param inst The program instance.
 * @param groupCount The number of groups or tribe to simulate.
 * @param groupSize The number of individuals inside a group or tribe.
 * @param generations The number of generations to evolve.
 * */
TSPError GeneticSolve(Instance *inst, int groupCount, int groupSize, int generations);

/**
 * Solves the problem using Bender's method.
 * @param inst The program instance.
 * @param maxRelaxationDepth The maximum recursion depth at which the algorithm produces relaxation cuts.
 * @param patch The patching mode (Quick or Exact).
 */ 
TSPError BendersSolve(Instance *inst, int maxRelaxationDepth, PatchMode patch);

/**
 * Improves the input solution usign the 2-OPT method.
 * @param inst The program instance.
 * @param sol The solution to improve.
 * */ 
TSPError Improve2OPT(const Instance *inst, Solution *sol);
/**
 * Improves the input solution usign the tabù search method.
 * @param inst The program instance.
 * @param sol The solution to improve.
 * @param queueMode The mode of the tabu queue (fixed, steps, zigzag, intensification).
 * @param minTabuSize The minimum size of the tabu queue.
 * @param maxTabuSize The maximum size of the tabu queue.
 * @param period The period for changing the trend of the list (growing or shrinking).
 * */ 
TSPError ImproveTabuSearch(Instance *inst, Solution *sol, TabuSearchMode queueMode, float minTenureRatio, float maxTenureRatio, int period);
/**
* Improves the best solution using the Variable Neighborhood Search (VNS) metaheuristic.
* @param inst The program instance.
* @param sol The solution to improve.
* @param kickType The kick mode (2opt or 3opt).
* @param cmin The minimum kick coefficient (cmin * sqrt(n)).
* @param cmax The maximum kick coefficient (cmax * sqrt(n)).
*/ 
TSPError VariableNeighborhoodSearch(Instance *inst, Solution *sol, VNSKicktMode kickType, float cmin, float cmax);


/**
 * @brief Improves the best solution using the Hard Fixing matheuristic.
 * @param inst The program instance containing the current best solution and parameters.
 */
TSPError HardFixingRefine(Instance *inst);


/**
 * @brief Improves the best solution using the Local Branch matheuristic.
 * @param inst The program instance containing the current best solution and parameters.
 * @param k The starting value of the maximum edges to modify.
 * @param steps The maximum number of steps to apply.
 */
TSPError LocalBranchRefine(Instance *inst, int k, int steps);


/* ---------------------------------- SPECIALIZED SOLVER METHODS --------------------------------  */


double ComputeNearestNeighbor(int *seq, int n, const Instance *inst);

double Best2OPTMove(const Instance *inst, Solution *sol, int *pa, int *pb);
void   Apply2OPTMove(Solution *sol, int pa, int pb, double delta);
void   Kick3opt(const Instance *inst, Solution *sol, unsigned int *rand);
void   Kick2opt(const Instance *inst, Solution *sol, unsigned int *rand);

double ContinueExtraMileage(int *seq, double cost, int visited, const Instance *inst);


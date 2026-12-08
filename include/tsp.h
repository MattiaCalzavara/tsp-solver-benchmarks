#pragma once 

#include <stdbool.h>
#include <time.h>

typedef struct { double X, Y; } Point;
typedef struct 
{ 
    int   *Seq;
    double Cost;
} Solution;

typedef enum 
{
    SOLVER_NEAREST_NEIGHBOR = 0,
    SOLVER_MULTISTART_NEAREST_NEIGHBOR,
    SOLVER_EXTRA_MILAGE,
    SOLVER_KGRASP,
    SOLVER_AGRASP,
    SOLVER_GENETIC,
    SOLVER_BENDER,
} SolverType;

typedef enum 
{
    EXTRA_MILEAGE_INIT_RAND,         // Initialize 3 random vertices.
    EXTRA_MILEAGE_INIT_MOST_DISTANT, // Initialize the 2 most distant nodes.
    EXTRA_MILEAGE_INIT_CONVEX_HULL,  // Initialize the convex hull of the set.
} ExtraMileageInitMode;

typedef enum {
    KICK_2OPT, // use 2opt policy
    KICK_3OPT, // use 3opt policy
} VNSKicktMode;

typedef enum {
    REFINEMENT_NONE,
    REFINEMENT_VNS,
    REFINEMENT_TABU_SEARCH,
    REFINEMENT_HARD_FIX,
    REFINEMENT_LOCAL_BRANCH,
} RefinementType;

typedef enum {
    TABUSEARCH_FIXED,
    TABUSEARCH_STEPS,// queue every n steps changes its lenght
    TABUSEARCH_ZIGZAG, //lenght increases until a max and then decreases of one at each step
    TABUSEARCH_INTENSIFICATION, // queue clears when a new best solution is found
} TabuSearchMode;

typedef enum {
    PATCH_QUICK,
    PATCH_EXACT,
} PatchMode;

typedef struct 
{
    char  *InputFile;
    int    NodeCount;
    int    TimeLimit;
    int    MaxThreads;
    Point *Coords;

    Solution BestSol;

    time_t       StartTime; 
    unsigned int Rand;
    bool Use2OPT;

    struct {
        RefinementType Type;
        union {
            struct {
                int K, Steps;
            } LocalBranch;
            
            struct {
                TabuSearchMode Mode;
                float MinTenure, MaxTenure;
                int Period;
            } TabuSearch;

            struct {
                VNSKicktMode KickType;
                float CMin, CMax;
            } VNS;
        };

    } Refinement;

    struct {
        SolverType Type;
        union {
            ExtraMileageInitMode ExtraMilageInit;
            struct {
                int    K;
                float  Prob;
                double Alpha;
                int MaxIterations;
            } Grasp;
            struct {
                int GroupCount, GroupSize, Generations;
            } Genetic;
            int GeneticData[3]; // used to easily insert genetic data.
            struct {
                int MaxRelaxationDepth;
                PatchMode PatchMode;
            } Bender;
        }; 
    } Solver;

    double      *DistanceMatrix;
} Instance;

#define INSTANCE_INIT (Instance) { NULL, 0, INT_MAX, -1, NULL, { NULL, INFINITY }, time(NULL), time(NULL), false, { REFINEMENT_NONE, { } }, { SOLVER_NEAREST_NEIGHBOR, { } }, NULL }
void Instance_SetCoords(Instance *inst, const Point *coords, int n);
void Instance_Destroy(Instance *inst);


typedef enum
{
    TSP_OK = 0,
    TSP_INVALID_SOLVER_MODE,
    TSP_INVALID_SOLVER_PARAMS,
    TSP_INVALID_REFINEMENT_MODE,
    TSP_INVALID_REFINEMENT_PARAMS,
    TSP_INVALID_INPUT_FILEPATH,
    TSP_NO_CPLEX,
    TSP_TIME_LIMIT
} TSPError;

/**
 * Solves the problem using the instance settings.
 * @param inst The problem instance.
 */ 
TSPError Solve(Instance *inst);


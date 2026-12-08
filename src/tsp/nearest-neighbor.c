#include "tsp-internal.h"
#include "debug.h"
#include "tsp.h"
#include "utilities.h"
#include <math.h>
#include <pthread.h>
#include <stdlib.h>

double ComputeNearestNeighbor(int *seq, int start, const Instance *inst)
{
    double cost = 0.0;
    int nodeCount = inst->NodeCount;

    for (int i = 0; i < nodeCount; i++)
        seq[i] = i;

    // set initial node
    int p = 0;
    int i = start;
    int tmp = seq[p];
    seq[p] = seq[i];
    seq[i] = tmp;
    p++;

    while(p < nodeCount)
    {
        // find closest
        int    minNode = -1;
        double minCost = INFINITY;
        for (int j = p; j < nodeCount; j++)
        {
            double c = Cost(inst, seq[p - 1], seq[j]);
            if(c < minCost)
            {
                minCost = c;
                minNode = j;
            }
        }
        TSP_ASSERT(DBG_LOW, minNode >= 0, "Min node not found!");

        i = minNode;
        
        tmp = seq[p];
        seq[p] = seq[i];
        seq[i] = tmp;
        cost += minCost;

        p++;
        
        //check time limit
        if(TimeLimitExceeded(inst))
            return INFINITY;
    }

    // add closing edge cost 
    cost += Cost(inst, seq[0], seq[nodeCount - 1]);

    TSP_ASSERT(DBG_HIGH, AssertTour((Solution){ seq, cost }, inst), "Failed to validate NN tour!");
    return cost;
}

TSPError NearestNeighborSolve(Instance *inst)
{
    TSP_ASSERT(DBG_LOW, inst && inst->NodeCount, "Empty instance recieved!");
    
    Solution sol;
    sol.Seq  = (int*) malloc(inst->NodeCount * sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, sol.Seq, "Out of memory!");
    
    sol.Cost = ComputeNearestNeighbor(sol.Seq, Rand(&inst->Rand) % inst->NodeCount, inst);
    
    
    if(inst->Use2OPT)
        Improve2OPT(inst, &sol);

    Instance_UpdateSolution_Move(inst, &sol);
    Solution_Destroy(&sol);
    
    if(sol.Cost == INFINITY)
        return TSP_TIME_LIMIT;

    TSP_IFPLOTTING(PlotTour(inst->Coords, &inst->BestSol, NULL, inst->NodeCount));
    return TSP_OK;
}

typedef struct
{
    Solution BestSol;
    Instance *Instance;
    int *ScratchSeq;
    int Begin, End;
    bool Use2OPT;
    bool TimeLimitExpired;
     
    // Needed by GRASP methods
    unsigned int Rand;
    union {
        struct {
            int K;
            int Prob;
        };
        float Alpha;
    } GRASP;
} iThreadArgs;
TSP_IFPLOTTING(static bool iDebugComputed = false;)

void iMultistartWorker(void *args)
{
    iThreadArgs *targs = (iThreadArgs*) args;
    
    int *seq = targs->ScratchSeq;
    Instance *inst = targs->Instance;

    int begin = targs->Begin;
    int end   = targs->End;
    int n     = inst->NodeCount;
    for(int i = begin; i < end; i++)
    {
        double cost = ComputeNearestNeighbor(seq, i, inst);
        if(cost == INFINITY)
        {
            targs->TimeLimitExpired = true;
            return;
        }
        
        Solution sol = { seq, cost };
        if(targs->Use2OPT)
            Improve2OPT(inst, &sol);
        
        if(LowerThan(sol.Cost, targs->BestSol.Cost))
            Solution_Copy(&targs->BestSol, &sol, n);

        TSP_IFPLOTTING(
            static pthread_mutex_t mutex = PTHREAD_MUTEX_INITIALIZER;

            pthread_mutex_lock(&mutex);
            bool updated = Instance_UpdateSolution_Copy(inst, targs->BestSol);
            iDebugComputed = iDebugComputed | updated;
            if(updated)
                PlotTour(inst->Coords, &targs->BestSol, NULL, inst->NodeCount);
            pthread_mutex_unlock(&mutex);
        );
    }

    targs->TimeLimitExpired = false;
}
TSPError MultistartNearestNeighborSolve(Instance *inst)
{
    TSP_IFPLOTTING(iDebugComputed = false); // Reset debug computed tracker
    TSP_ASSERT(DBG_LOW, inst && inst->NodeCount, "Empty instance recieved!");
    
    int n = inst->NodeCount;
    int threadCount = Instance_MaxThreads(inst);
    threadCount = TSP_MIN(threadCount, n); // Avoid having more threads than starts

    iThreadArgs *args = (iThreadArgs*) malloc(threadCount * sizeof(iThreadArgs));
    int *buffer = (int*) malloc(2 * threadCount * n * sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, args && buffer, "Out of memory!");
    
    int startsPerThread = n / threadCount;
    for (int t = 0; t < threadCount; t++) 
    {
        args[t].BestSol.Seq  = buffer + 2 * t * n;
        args[t].BestSol.Cost = INFINITY;
        args[t].Instance = inst;
        args[t].ScratchSeq = buffer + (2 * t + 1) * n;
        args[t].Begin = t * startsPerThread;
        args[t].End   = t == threadCount - 1 ? n : (t + 1) * startsPerThread;
        args[t].Use2OPT = inst->Use2OPT;
        args[t].TimeLimitExpired = false;
        ThreadPool_SetArgs(t, &args[t]);
    }
    
    if(threadCount > 1)
    {
        ThreadPool_Create(threadCount, iMultistartWorker);
        ThreadPool_Run();
        ThreadPool_Destroy();
    }
    else iMultistartWorker(args);

    bool computed = false;
    bool timeExpired = false;
    TSP_IFPLOTTING(computed = iDebugComputed); // If plotting is active, it may be already updated

    for(int t = 0; t < threadCount; t++)
    {
        bool updated = Instance_UpdateSolution_Copy(inst, args[t].BestSol);
        computed = computed || updated;
        timeExpired = timeExpired || args[t].TimeLimitExpired; 

        TSP_IFPLOTTING(if(updated) PlotTour(inst->Coords, &args[t].BestSol, NULL, inst->NodeCount));
    }

    free(buffer);
    free(args);
    if(!computed && timeExpired)
        return TSP_TIME_LIMIT;
    return TSP_OK;
}



/* ---------------------------- GRASP ------------------------------- */ 


#define TSP_NOISE_PRECISION 12

static double iRandomNoise(unsigned int *rand)
{
    double acc = 0.0;
    for(int i = 0; i < TSP_NOISE_PRECISION; i++)
        acc += (double)Rand(rand) / TSP_RAND_MAX; // value in [0,1]

    return acc - (double)TSP_NOISE_PRECISION / 2;
}
double iComputeAlphaGRASP(int *seq, const Instance *inst, double alpha, unsigned int *rand)
{
    double cost = 0.0;
    int    n    = inst->NodeCount;

    for (int i = 0; i < n; i++)
        seq[i] = i;

    // set initial node
    int p = 0;
    int i = Rand(rand) % n;
    int tmp = seq[p];
    seq[p] = seq[i];
    seq[i] = tmp;
    p++;

    while(p < n)
    {
        // find closest
        int    minNode = -1;
        double minCost = INFINITY;
        for (int j = p; j < n; j++)
        {
            double r = (1 + alpha * iRandomNoise(rand));
            double c = TSP_MAX(r, 0.0) * Cost(inst, seq[p - 1], seq[j]);
            if(c < minCost)
            {
                minCost = c;
                minNode = j;
            }
        }
        TSP_ASSERT(DBG_LOW, minNode >= 0, "Min node not found!");

        i = minNode;
        
        tmp = seq[p];
        seq[p] = seq[i];
        seq[i] = tmp;
        cost += Cost(inst, seq[p - 1], seq[p]);

        p++;
        if(TimeLimitExceeded(inst))
            return INFINITY;
    }

    // add closing edge cost 
    cost += Cost(inst, seq[0], seq[n - 1]);
    return cost;
}
void iAlphaGraspWorker(void *args) 
{
    iThreadArgs *targs = (iThreadArgs*)args;
    Instance *inst = targs->Instance;
    
    float alpha = targs->GRASP.Alpha;
    int   *seq  = targs->ScratchSeq;
    double cost = 0.0;
    int    n    = inst->NodeCount;
    
    int begin = targs->Begin;
    int end   = targs->End;
    for(int i = begin; i < end; i++)
    {
        double cost = iComputeAlphaGRASP(seq, inst, alpha, &targs->Rand);
        if(cost == INFINITY)
        {
            targs->TimeLimitExpired = true;
            return;
        }

        Solution sol = { seq, cost };
        if(targs->Use2OPT)
            Improve2OPT(inst, &sol);
        
        if(LowerThan(sol.Cost, targs->BestSol.Cost))
            Solution_Copy(&targs->BestSol, &sol, n);

        TSP_IFPLOTTING(
            static pthread_mutex_t mutex = PTHREAD_MUTEX_INITIALIZER;

            pthread_mutex_lock(&mutex);
            bool updated = Instance_UpdateSolution_Copy(inst, targs->BestSol);
            iDebugComputed = iDebugComputed | updated;
            if(updated)
                PlotTour(inst->Coords, &targs->BestSol, NULL, inst->NodeCount);
            pthread_mutex_unlock(&mutex);
        );
    }
    
    targs->TimeLimitExpired = false;
}
TSPError AlphaGRASPSolve(Instance *inst, double alpha, int maxIterations)
{
    TSP_IFPLOTTING(iDebugComputed = false); // Reset debug computed tracker
    if(alpha < 0)
        return TSP_INVALID_SOLVER_PARAMS;

    TSP_LOG(LOG_INFO, "Solving instance with GRASP [alpha=%.3lf]", alpha);
    TSP_ASSERT(DBG_LOW, inst && inst->NodeCount, "Empty instance recieved!");
    
    
    int n = inst->NodeCount;
    int threadCount = Instance_MaxThreads(inst);
    threadCount = TSP_MIN(threadCount, maxIterations);

    iThreadArgs *args = (iThreadArgs*) malloc(threadCount * sizeof(iThreadArgs));
    int *buffer = (int*) malloc(2 * threadCount * n * sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, args && buffer, "Out of memory!");
    
    int startsPerThread = maxIterations / threadCount;
    for (int t = 0; t < threadCount; t++) 
    {
        args[t].BestSol.Seq  = buffer + 2 * t * n;
        args[t].BestSol.Cost = INFINITY;
        args[t].Instance = inst;
        args[t].ScratchSeq = buffer + (2 * t + 1) * n;
        args[t].Begin = t * startsPerThread;
        args[t].End   = t == threadCount - 1 ? maxIterations : (t + 1) * startsPerThread;
        args[t].Use2OPT = inst->Use2OPT;
        args[t].TimeLimitExpired = false;

        args[t].GRASP.Alpha = alpha;
        args[t].Rand = Rand(&inst->Rand);

        ThreadPool_SetArgs(t, &args[t]);
    }
    
    if(threadCount > 1)
    {
        ThreadPool_Create(threadCount, iAlphaGraspWorker);
        ThreadPool_Run();
        ThreadPool_Destroy();
    }
    else iAlphaGraspWorker(args);

    bool computed = false;
    bool timeExpired = false;
    TSP_IFPLOTTING(computed = iDebugComputed); // If plotting is active, it may be already updated

    for(int t = 0; t < threadCount; t++)
    {
        bool updated = Instance_UpdateSolution_Copy(inst, args[t].BestSol);
        computed = computed || updated;
        timeExpired = timeExpired || args[t].TimeLimitExpired; 

        TSP_IFPLOTTING(if(updated) PlotTour(inst->Coords, &args[t].BestSol, NULL, inst->NodeCount));
    }

    free(buffer);
    free(args);
    if(!computed && timeExpired)
        return TSP_TIME_LIMIT;
    return TSP_OK;
}

/* -------------------------------------------- KGRASP -------------------------------------------- */

typedef struct 
{
    int    Id;
    double Cost;
} iPointDist;
static inline int iComparePointDist(const void *a, const void *b) 
{ 
    double l = ((iPointDist*)a)->Cost;
    double r = ((iPointDist*)b)->Cost;
    if(r == l)
        return 0;
    return r < l ? +1 : -1;
}
double iComputeKGrasp(int *seq, const Instance *inst, int k, float prob, unsigned int *rand, iPointDist *ranking)
{
    double cost = 0.0;
    int n = inst->NodeCount;

    for (int i = 0; i < n; i++)
        seq[i] = i;

    // set initial node
    int p = 0;
    int i = Rand(rand) % n;
    int tmp = seq[p];
    seq[p] = seq[i];
    seq[i] = tmp;
    p++;

    while(p < n)
    {
        // sort the points by distance creating a ranking
        for(int j = p; j < n; j++)
            ranking[j] = (iPointDist){ j, Cost(inst, seq[p - 1], seq[j]) };
        qsort(ranking + p, n - p, sizeof(iPointDist), iComparePointDist);
        
        // select the node
        bool event = (float)Rand(rand) / (float)TSP_RAND_MAX < prob;
        int chosenIdx = event ? Rand(rand) % TSP_MIN(k, n - p) : 0;
        
        i = ranking[p + chosenIdx].Id;
        cost += ranking[p + chosenIdx].Cost;
        
        tmp = seq[p];
        seq[p] = seq[i];
        seq[i] = tmp;
        p++;
        
        //check time limit
        if(TimeLimitExceeded(inst))
            return INFINITY;
    }

    // add closing edge cost 
    cost += Cost(inst, seq[0], seq[n - 1]);
    return cost;
}

void iKGraspWorker(void *args) 
{
    iThreadArgs *targs = (iThreadArgs*)args;
    Instance *inst = targs->Instance;
    
    int   k    = targs->GRASP.K;
    float prob = targs->GRASP.Prob;
    int  *seq  = targs->ScratchSeq;
    int   n    = inst->NodeCount;
    
    // Allocate ranking array once per thread to avoid massive malloc/free overhead in loops
    iPointDist *ranking = (iPointDist*)malloc(sizeof(iPointDist) * n);
    TSP_ASSERT(DBG_ALWAYS, ranking, "Out of memory!");

    int begin = targs->Begin;
    int end   = targs->End;
    
    for(int i = begin; i < end; i++)
    {
        double cost = iComputeKGrasp(seq, inst, k, prob, &targs->Rand, ranking);
        if(cost == INFINITY)
        {
            targs->TimeLimitExpired = true;
            free(ranking);
            return;
        }

        Solution sol = { seq, cost };
        if(targs->Use2OPT)
            Improve2OPT(inst, &sol);
        
        if(LowerThan(sol.Cost, targs->BestSol.Cost))
            Solution_Copy(&targs->BestSol, &sol, n);

        TSP_IFPLOTTING(
            static pthread_mutex_t mutex = PTHREAD_MUTEX_INITIALIZER;
            pthread_mutex_lock(&mutex);
            bool updated = Instance_UpdateSolution_Copy(inst, targs->BestSol);
            iDebugComputed = iDebugComputed | updated;
            if(updated)
                PlotTour(inst->Coords, &targs->BestSol, NULL, inst->NodeCount);
            pthread_mutex_unlock(&mutex);
        );
    }
    
    free(ranking);
    targs->TimeLimitExpired = false;
}

TSPError KGRASPSolve(Instance *inst, int k, float prob, int maxIterations)
{
    TSP_IFPLOTTING(iDebugComputed = false); // Reset debug computed tracker
    if(k <= 0 || prob < 0 || prob > 1)
        return TSP_INVALID_SOLVER_PARAMS;

    TSP_LOG(LOG_INFO, "Solving instance with GRASP [k=%d, prob=%.2f]", k, prob);
    TSP_ASSERT(DBG_LOW, inst && inst->NodeCount, "Empty instance recieved!");
    
    int n = inst->NodeCount;
    int threadCount = Instance_MaxThreads(inst);
    threadCount = TSP_MIN(threadCount, maxIterations); // Avoid spawning more threads than iterations

    iThreadArgs *args = (iThreadArgs*) malloc(threadCount * sizeof(iThreadArgs));
    int *buffer = (int*) malloc(2 * threadCount * n * sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, args && buffer, "Out of memory!");
    
    int startsPerThread = maxIterations / threadCount;
    for (int t = 0; t < threadCount; t++) 
    {
        args[t].BestSol.Seq  = buffer + 2 * t * n;
        args[t].BestSol.Cost = INFINITY;
        args[t].Instance = inst;
        args[t].ScratchSeq = buffer + (2 * t + 1) * n;
        
        args[t].Begin = t * startsPerThread;
        args[t].End = t != threadCount - 1 ? (t + 1) * startsPerThread : maxIterations;
        
        args[t].Use2OPT = inst->Use2OPT;
        args[t].TimeLimitExpired = false;

        args[t].GRASP.K = k;
        args[t].GRASP.Prob = prob;
        args[t].Rand = Rand(&inst->Rand);

        ThreadPool_SetArgs(t, &args[t]);
    }
    
    if(threadCount > 1)
    {
        ThreadPool_Create(threadCount, iKGraspWorker);
        ThreadPool_Run();
        ThreadPool_Destroy();
    }
    else iKGraspWorker(args);

    bool computed = false;
    bool timeExpired = false;
    TSP_IFPLOTTING(computed = iDebugComputed);

    for(int t = 0; t < threadCount; t++)
    {
        bool updated = Instance_UpdateSolution_Copy(inst, args[t].BestSol);
        computed = computed || updated;
        timeExpired = timeExpired || args[t].TimeLimitExpired; 

        TSP_IFPLOTTING(if(updated) PlotTour(inst->Coords, &args[t].BestSol, NULL, inst->NodeCount));
    }

    free(buffer);
    free(args);
    
    if(!computed && timeExpired)
        return TSP_TIME_LIMIT;
    return TSP_OK;
}

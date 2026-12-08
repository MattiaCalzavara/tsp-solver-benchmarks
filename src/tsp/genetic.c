#include "tsp-internal.h"
#include "debug.h"
#include "tsp.h"
#include "utilities.h"
#include <math.h>
#include <pthread.h>
#include <stdint.h>

typedef struct 
{
    int     Begin;
    int     End;
    int    *Groups;
    int    *Gen;
    int    *Seqs;
    double *Costs;
    int PopulationSize;
    int Mutations;
    int Corrections;
    int GroupSize;
    unsigned int Rand;
    Instance *Inst;
} iThreadArgs;

/** Initialize the population. */
static void iInitializerWorker(void *args)
{
    iThreadArgs *targs = (iThreadArgs*) args;
    const Instance *inst = targs->Inst;
    int n = inst->NodeCount;
    int *seqs = targs->Seqs;
    int *groups = targs->Groups;
    double *costs = targs->Costs; 
    int groupSize = targs->GroupSize;

    int begin = targs->Begin;
    int end   = targs->End;
    int prevGroup = -1;

    Solution ancestor = SOLUTION_INITN(n);
    for(int i = begin; i < end; i++)
    {
        int group = i / groupSize;
        
        if(group != prevGroup) // At each new group create a new ancestor
        {
            ancestor.Cost = ComputeNearestNeighbor(ancestor.Seq, group % n, inst);
            if(ancestor.Cost == INFINITY) // Time limit expired
            {
                Solution_Destroy(&ancestor);
                return;
            }
        }
        
        Solution sol = { seqs + i * n, 0.0 };
        Solution_Copy(&sol, &ancestor, n);

        int opts = TSP_MAX((int)(n * .05f), 10);
        for(int k = 0; k < opts / 2; k++)
            Kick2opt(inst, &sol, &targs->Rand);
        for(int k = 0; k < opts; k++)
        {
            int pa, pb;
            double delta = Best2OPTMove(inst, &sol, &pa, &pb);
            if(LowerThan(delta, 0))
                Apply2OPTMove(&sol, pa, pb, delta);
            else break;
        }

        costs[i]  = sol.Cost;
        groups[i] = group;
        TSP_ASSERT(DBG_LOW, AssertTour(sol, inst), "Failed to validate generated individual tour!"); 

        prevGroup = group;
    }

    Solution_Destroy(&ancestor);
}
static void iInitializeGroups(iThreadArgs *args, int maxThreadCount, int populationSize, int groupSize, int groupCount)
{
    int threadCount = TSP_MIN(maxThreadCount, groupCount);
    int individualsPerThread = groupCount / threadCount * groupSize;
    for (int t = 0; t < threadCount; t++) 
    {
        args[t].Begin = t * individualsPerThread;
        args[t].End = t == threadCount - 1 ? populationSize : (t + 1) * individualsPerThread;
    }
    
    // Run initialization in parallel
    if(threadCount > 1)
    {
        ThreadPool_Create(threadCount, iInitializerWorker);
        ThreadPool_Run();
        ThreadPool_Destroy();
    }
    else iInitializerWorker(args); // Avoid using threads if its using one thread
}

static void iDetermineSurvivors(int *gen, double *costs, int populationSize, unsigned int *rand)
{
    int halfPopulationSize = populationSize / 2;
    double totalCost = 0.0;
    double minCost = INFINITY;
    double maxCost = 0.0;
    for (int i = 0; i < populationSize; i++)
    {
        double c = costs[i];
        totalCost += c;
        if (c < minCost) minCost = c;
        if (c > maxCost) maxCost = c;
    }
    double costBase = minCost - 1;
    double deltaCost = totalCost - populationSize * costBase;

    Bitset killed = Bitset_Create(populationSize);
    // randomly choose what individual to kill 
    int d = 0;
    while (d < halfPopulationSize)
    {
        double pick = (double)Rand(rand) / TSP_RAND_MAX * (deltaCost);
        int i = 0;
        double threshold = costs[0] - costBase;
        while(threshold < pick && i < populationSize - 1) // Avoid drifting over due to floating point errors
            threshold += costs[++i] - costBase;

        if(Bitset_Get(killed, i))
            continue;

        gen[d + halfPopulationSize] = i;
        Bitset_Set(killed, i);
        d++;
    }
    // save all the non-killed individuals 
    for (int i = 0, j = 0; i < populationSize; i++)
    {
        if(!Bitset_Get(killed, i))
        {
            gen[j] = i;
            j++;
        }
    }

    Bitset_Destroy(killed);
}

/* ------------------------------------------------------------- */


static void iCrossOver(Solution *child, const Solution *leftParent, const Solution *rightParent, int mutations, int corrections, const Instance *inst, unsigned int *rand)
{
    int n = inst->NodeCount;
    Bitset visited = Bitset_Create(n);

    // copy the first half of the parents
    int pivot = Rand(rand) % n; // Custom thread-safe rand
    for (int j = 0; j < pivot; j++) 
    {
        child->Seq[j] = leftParent->Seq[j];
        Bitset_Set(visited, child->Seq[j]);
    }

    // copy the second half of the other parent, skipping duplicates 
    int p = pivot;
    for (int j = pivot; j < n; j++) 
    {
        int candidate1 = rightParent->Seq[j];
        // second half
        if (!Bitset_Get(visited, candidate1))
        {
            child->Seq[p++] = candidate1;
            Bitset_Set(visited, candidate1);
        }
    }

    // copy the unvisited nodes in the upper half 
    int u = p;
    for(int j = 0; j < pivot; j++) // unvisited nodes are in the lower half of right parent 
    {
        int outnode = rightParent->Seq[j];
        if(!Bitset_Get(visited, outnode))
            child->Seq[u++] = outnode;
    }

    // add excluded nodes with extra mileage
    child->Cost = PartialTourCost(child->Seq, inst, p);
    child->Cost = ContinueExtraMileage(child->Seq, child->Cost, p, inst);

    // Apply mutations 
    for(int i = 0; i < mutations; i++)
        Kick2opt(inst, child, rand);

    // Correct the tour
    for(int i = 0; i < corrections; i++)
    {
        int pa, pb;
        double delta = Best2OPTMove(inst, child, &pa, &pb);
        if(LowerThan(delta, 0))
            Apply2OPTMove(child, pa, pb, delta);
        else break;
    }

    Bitset_Destroy(visited);
}


static void iCrossoverWorker(void *args)
{
    iThreadArgs *targs = (iThreadArgs*)args;
    int begin = targs->Begin;
    int end   = targs->End;
    
    int *gen = targs->Gen;
    int *groups = targs->Groups;
    int survivorsCount = targs->PopulationSize / 2;
    
    const Instance *inst = targs->Inst;
    int    *seqs = targs->Seqs;
    double *costs = targs->Costs;
    int n = inst->NodeCount;

    int mutations   = targs->Mutations;
    int corrections = targs->Corrections;

    for(int i = begin; i < end; i += 2)
    {   
        int parentAId = gen[i];
        int parentBId = gen[i + 1];
        int childAId  = gen[survivorsCount + i];
        int childBId  = gen[survivorsCount + i + 1];

        Solution parentA = { seqs + parentAId * n, costs[parentAId] };
        Solution parentB = { seqs + parentBId * n, costs[parentBId] };
        Solution childA  = { seqs + childAId  * n, 0.0 };
        Solution childB  = { seqs + childBId  * n, 0.0 };

        iCrossOver(&childA, &parentA, &parentB, Rand(&targs->Rand) % mutations, Rand(&targs->Rand) % corrections, inst, &targs->Rand);
        iCrossOver(&childB, &parentB, &parentA, Rand(&targs->Rand) % mutations, Rand(&targs->Rand) % corrections, inst, &targs->Rand);

        costs[childAId] = childA.Cost;
        costs[childBId] = childB.Cost;
        groups[childAId] = groups[parentAId];
        groups[childBId] = groups[parentBId];

        TSP_ASSERT(DBG_MID, AssertTour(childA, inst), "Failed to validate child A tour!");
        TSP_ASSERT(DBG_MID, AssertTour(childB, inst), "Failed to validate child B tour!");
    }
}
static void iReproduce(int *groups, int *gen, int populationSize, bool multithread, iThreadArgs *args)
{ 
    // create random pairs for reproduction, all surviovors will be parents only once
    int survivorsCount = populationSize / 2;

    // croosover e mutation process
    // for every pair 2 sons, each created by combinig the first half with the other second
    for (int i = 0; i < survivorsCount - 1; i += 2) 
    {
        int parentAId = gen[i];

        // Find a mete in another group 
        int swap = i + 1;
        // Scan forward to find an individual from a different group
        while (swap < survivorsCount && groups[gen[swap]] == groups[parentAId])
            swap++; 
        if (swap < survivorsCount)
        {
            int swapTemp = gen[i + 1];
            gen[i + 1] = gen[swap];
            gen[swap] = swapTemp;
        }
    }

    // Parallel Crossover 
    if(multithread)
        ThreadPool_Run();
    else 
        iCrossoverWorker(args);
}


TSPError GeneticSolve(Instance *inst, int groupCount, int groupSize, int generations)
{
    if(groupCount <= 0 || groupSize <= 0 || generations <= 0)
        return TSP_INVALID_SOLVER_PARAMS;
    int n = inst->NodeCount;
    int populationSize = groupSize * groupCount;

    int minCorrections = TSP_MAX((int)(n * .03f), 5);
    int minMutations   = TSP_MAX((int)(n * .02f), 5);
    int maxCorrections = TSP_MAX((int)(n * .25f), 5);
    int maxMutations   = TSP_MAX((int)(n * .15f), 5);

    int mutations   = minMutations + (maxMutations - minMutations) / 2;
    int corrections = minMutations + (maxCorrections - minMutations) / 2;
    
    TSP_LOG(LOG_INFO, "Solving instance with Genetic Algorithm [population=%d, generations=%d].", populationSize, generations);
    TSP_ASSERT(DBG_LOW, inst->NodeCount, "Empty instance recieved!");
    TSP_ASSERT(DBG_ALWAYS, populationSize > 0 && populationSize % 4 == 0, "Population size must be > 0 and divisible by 4.");

    //vector of solution
    int    *seqs  = (int*   )malloc(sizeof(int) * n * populationSize);
    double *costs = (double*)malloc(sizeof(double)  * populationSize);
    int    *gen   = (int*   )malloc(sizeof(int)     * populationSize);
    int    *groups = (int*  )malloc(sizeof(int)     * populationSize);
    
    // Setup threads 
    int threadCount = TSP_MIN(TSP_MAX_THREADS, inst->MaxThreads != -1 ? inst->MaxThreads : GetMaxThreads());
    threadCount = TSP_MIN(threadCount, groupCount); // Use at most one thread per group
    iThreadArgs *args = (iThreadArgs*) malloc(threadCount * sizeof(iThreadArgs));

    TSP_ASSERT(DBG_ALWAYS, seqs && costs && gen && groups && args, "Out of memory!");
    
    for (int t = 0; t < threadCount; t++) 
    {
        args[t].Groups = groups;
        args[t].Seqs   = seqs;
        args[t].Costs  = costs;
        args[t].Gen    = gen;
        args[t].PopulationSize = populationSize;
        args[t].Rand = SetRand(inst->Rand + t);
        args[t].Inst = inst;
        args[t].GroupSize = groupSize;
    }
    for (int i = 0; i < threadCount; i++)
        ThreadPool_SetArgs(i, &args[i]);
    

    iInitializeGroups(args, threadCount, populationSize, groupSize, groupCount);
    
    int survivorsCount = populationSize / 2;
    int totalPairs = survivorsCount / 2; 
    int pairsPerThread = totalPairs / threadCount;
    for (int t = 0; t < threadCount; t++) 
    {
        args[t].Begin = t * pairsPerThread * 2;
        args[t].End = t == threadCount - 1 ? survivorsCount - 1 : (t + 1) * pairsPerThread * 2;
    }
    if(threadCount > 1)
        ThreadPool_Create(threadCount, iCrossoverWorker);
    
    double prevMinCost = INFINITY;
    for(int g = 0; g < generations && !TimeLimitExceeded(inst); g++)
    {
        for(int t = 0; t < threadCount; t++) // update corrections and mutations
        {
            args[t].Mutations   = mutations;
            args[t].Corrections = corrections;
        }

        iDetermineSurvivors(gen, costs, populationSize, &inst->Rand);
        iReproduce(groups, gen, populationSize, threadCount > 1, args);
        
        
        double minCost = costs[0];
        double totalCost = costs[0];
        int    minTour = 0;
        for(int i = 1; i < populationSize; i++)
        {
            if(costs[i] < minCost)
            {
                minCost = costs[i];
                minTour = i;
            }
            totalCost += costs[i];
        }
        Instance_UpdateSolution_Copy(inst, (Solution){ seqs + n * minTour, minCost });
        if(Equal(prevMinCost, minCost))
        {
            corrections += 1;
            mutations   += 1;
        }
        else 
        {
            corrections -= 1;
            mutations   -= 1;
        }
        corrections = TSP_CLAMP(corrections, minCorrections, maxCorrections);
        mutations   = TSP_CLAMP(mutations  , minMutations, maxMutations);
        prevMinCost = minCost;

        TSP_LOG(LOG_INFO, "Corrections=%d, Mutations=%d", corrections, mutations);

        TSP_IFPLOTTING(
            PlotTour(inst->Coords, &inst->BestSol, NULL, n);
            PlotCosts(inst->BestSol.Cost, totalCost / populationSize);
        );
    }

    if(threadCount > 1)
        ThreadPool_Destroy();
    
    free(args);
    free(seqs);
    free(costs);
    free(gen);
    free(groups);

    return TSP_OK;
}

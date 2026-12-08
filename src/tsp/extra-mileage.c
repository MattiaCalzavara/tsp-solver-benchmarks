#include "tsp-internal.h"
#include "debug.h"
#include "tsp.h"
#include "utilities.h"
#include <math.h>

// h* = arg min h∈H cah + ca′h− caa′ then insert h* between a and a′
// initialization with 3 random nodes
#define CONVHULL_3D_ENABLE
#include "convhull_3d.h"

typedef struct { int Id; double Angle; } iHullPoint;
static int iCompareHullPoints(const void* a, const void* b) {
    double diff = ((iHullPoint*)a)->Angle - ((iHullPoint*)b)->Angle;
    if (diff > 0) return 1;
    if (diff < 0) return -1;
    return 0;
}

TSPError iInitExtraMileage(int *seq, int *visited, double *cost, ExtraMileageInitMode mode, Instance *inst)
{
    int n = inst->NodeCount;
    switch (mode)
    {
    case EXTRA_MILEAGE_INIT_RAND: // pick 3 at random 
        TSP_LOG(LOG_INFO, "Initializing Extra Milage with 3 random nodes.");
        for (int i = 0; i < 3; i++) 
        {
            int r = i + Rand(&inst->Rand) % (n - i);
            int temp = seq[i];
            seq[i] = seq[r];
            seq[r] = temp;
        }
        *visited = 3;

        // compute initial cost 
        *cost = Cost(inst, seq[0], seq[1]) + Cost(inst, seq[1], seq[2]) + Cost(inst, seq[2], seq[0]);
        break;
    case EXTRA_MILEAGE_INIT_MOST_DISTANT: //pick the two most distant node and create a simple cycle with those twonodes.
        TSP_LOG(LOG_INFO, "Initializing Extra Milage with two most distant nodes.");

        //find the two most distant nodes
        int maxI = -1, maxJ = -1;
        double maxCost = -INFINITY;
        for (int i = 0; i < n; i++)
        {
            for (int j = i + 1; j < n; j++)
            {
                double c = Cost(inst, seq[i], seq[j]);
                if(c > maxCost)
                {
                    maxCost = c;
                    maxI = i;
                    maxJ = j;
                }
            }
        }
        TSP_ASSERT(DBG_LOW, maxI >= 0 && maxJ >= 0, "Max nodes not found!");
        // swap the two most distant nodes to the first two positions
        int temp = seq[0];
        seq[0] = seq[maxI];
        seq[maxI] = temp;
        temp = seq[1];
        seq[1] = seq[maxJ];
        seq[maxJ] = temp;
        *visited = 2;
        // compute initial cost
        *cost = 2 * Cost(inst, seq[0], seq[1]); 
        break;
    case EXTRA_MILEAGE_INIT_CONVEX_HULL:
        TSP_LOG(LOG_INFO, "Initializing Extra Milage with Convex Hull.");
        // Convex Hull initialization using convhull_3d
        {
            // 1. Preparazione dati per convhull_3d (x, y, z=0)
            ch_vertex* coords = (ch_vertex*)malloc(n * sizeof(ch_vertex));
            TSP_ASSERT(DBG_ALWAYS, coords, "Out of memory!");
            for (int i = 0; i < n; i++) {
                coords[i].x = inst->Coords[seq[i]].X;
                coords[i].y = inst->Coords[seq[i]].Y;
                coords[i].z = 0.0; 
            }

            int* faces = NULL;
            int nFaces = 0;
            // Build the faces
            convhull_3d_build(coords, n, &faces, &nFaces);

            // Identify what nodes belong to the hull (unique)
            Bitset isOnHull = Bitset_Create(n);
            int hullCount = 0;
            for (int i = 0; i < nFaces * 3; i++) {
                int idx = faces[i];
                if (!Bitset_Get(isOnHull, idx)) {
                    Bitset_Set(isOnHull, idx);
                    hullCount++;
                }
            }

            // Compute the centroid of the hull points, necessary for the ordering
            double cx = 0, cy = 0;
            int* hullIndices = (int*)malloc(hullCount * sizeof(int));
            TSP_ASSERT(DBG_ALWAYS, hullIndices, "Out of memory!");
            int k = 0;
            for (int i = 0; i < n; i++) {
                if (Bitset_Get(isOnHull, i)) {
                    hullIndices[k++] = i;
                    cx += inst->Coords[i].X;
                    cy += inst->Coords[i].Y;
                }
            }
            cx /= hullCount;
            cy /= hullCount;

            // Sort the points based on the angle (clock or counterclockwise)
            iHullPoint* hp = (iHullPoint*)malloc(hullCount * sizeof(iHullPoint));
            TSP_ASSERT(DBG_ALWAYS, hp, "Out of memory!");

            for (int i = 0; i < hullCount; i++) {
                hp[i].Id = hullIndices[i];
                hp[i].Angle = atan2(inst->Coords[hp[i].Id].Y - cy, inst->Coords[hp[i].Id].X - cx);
            }

            qsort(hp, hullCount, sizeof(iHullPoint), iCompareHullPoints);

            // set the sequence
            for (int i = 0; i < hullCount; i++)
                seq[i] = hp[i].Id;
            
            // Set the remaining sequence indices
            int current = hullCount;
            for (int i = 0; i < n; i++)
                if (!Bitset_Get(isOnHull, i))
                    seq[current++] = i;

            // Compute the initial cost of the hull
            *visited = hullCount;
            *cost = 0;
            for (int i = 0; i < *visited; i++) {
                *cost += Cost(inst, seq[i], seq[(i + 1) % *visited]);
            }

            // Cleanup
            free(coords);
            free(faces);
            free(hullIndices);
            free(hp);
            Bitset_Destroy(isOnHull);
        }
        break; 
    default:
        TSP_ASSERT(DBG_LOW, false, "Invalid initialization method! [mode=%d]", mode);
        return TSP_INVALID_SOLVER_MODE;
        break;
    }

    return TSP_OK;
}

/** Recieves an initialized sub tour and completes the tour using the Extra Mileage policy returning the updated cost. */
double ContinueExtraMileage(int *seq, double cost, int visited, const Instance *inst)
{
    int n = inst->NodeCount;
    while(visited < n) 
    {
        // find farthest node 
        double maxCost = -INFINITY;
        int    maxPH   = -1;
        for (int ph = visited; ph < n; ph++)
        {
            // First, find the minimum distance from unvisited node 'ph' to the tour
            double minCostPA = INFINITY;
            for (int pa = 0; pa < visited; pa++) 
            {
                double c = Cost(inst, seq[ph], seq[pa]);
                minCostPA = TSP_MIN(minCostPA, c);
            }

            // Next, maximize that minimum distance
            if (minCostPA > maxCost) 
            {
                maxCost = minCostPA;
                maxPH   = ph;
            }
        }
        TSP_ASSERT(DBG_LOW, maxPH >= 0, "Max cost not found!");
        int ph = maxPH;

        // find best edge 
        double minDelta = INFINITY;
        int    minPA    = -1;
        for(int pa = 0; pa < visited; pa++)
        {
            int a     = seq[pa];
            int aSucc = seq[(pa + 1) % visited];
            int h     = seq[ph];
            double delta = Cost(inst, h, a) + Cost(inst, h, aSucc) - Cost(inst, a, aSucc);
            if(delta < minDelta)
            {
                minDelta = delta;
                minPA    = pa;
            }
        }
        TSP_ASSERT(DBG_LOW, minPA >= 0, "Minimum delta not found!");
        int    pa    = minPA;
        double delta = minDelta;
        
        // apply 
        int h = seq[ph]; 
        seq[ph] = seq[visited]; 
        for (int i = visited; i > pa + 1; i--) // shift
            seq[i] = seq[i - 1];
        seq[pa + 1] = h;
        
        cost += delta;
        visited++;

        if(TimeLimitExceeded(inst))
        {
            cost = INFINITY; // Unfinished
            break;
        }
    }
    
    TSP_ASSERT(DBG_HIGH, AssertTour((Solution){ seq, cost }, inst), "Failed to create tour with extra milage!");
    return cost;
}
TSPError ExtraMileageSolve(Instance *inst, ExtraMileageInitMode mode)
{
    TSP_ASSERT(DBG_LOW, inst->NodeCount, "Empty instance recieved!");
    
    int  n   = inst->NodeCount;
    int *seq = (int*) malloc(n * sizeof(int)); // This is the scratch seq vector
    double cost = 0.0;
    
    TSP_ASSERT(DBG_ALWAYS, seq, "Out of memory!");
    
    // initialize 
    for (int i = 0; i < n; i++)
        seq[i] = i;
    int visited = 0; // number of nodes currently in the tour

    TSPError err = iInitExtraMileage(seq, &visited, &cost, mode, inst);
    if(err != TSP_OK)
    {
        free(seq);
        return err;
    }
    cost = ContinueExtraMileage(seq, cost, visited, inst);

    Solution sol = { seq, cost };
    if(inst->Use2OPT)
        Improve2OPT(inst, &sol);
    
    Instance_UpdateSolution_Move(inst, &sol);
    TSP_IFPLOTTING(PlotTour(inst->Coords, &inst->BestSol, NULL, inst->NodeCount));
    
    Solution_Destroy(&sol);
    return cost != INFINITY ? TSP_OK : TSP_TIME_LIMIT;
}

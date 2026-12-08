#include "tsp-internal.h"
#include "utilities.h"
#include "debug.h"

// search for the best 2-opt move, return its delta and the involved edges in pa and pb
TSPError Improve2OPT(const Instance *inst, Solution *sol)
{
    while(!TimeLimitExceeded(inst))
    {
        int pa, pb;
        double delta = Best2OPTMove(inst, sol, &pa, &pb);
        
        if(LowerThan(delta, 0))
            Apply2OPTMove(sol, pa, pb, delta);
        else 
            break; // exit condition: no improving move found (maybe optimum reached)
    }
    TSP_ASSERT(DBG_MID, AssertTour(*sol, inst), "Failed to validate 2-opt improved tour!");
    return TSP_OK;
}

// search for the best 2-opt move, return its delta and the involved edges in pa and pb
double Best2OPTMove(const Instance *inst, Solution *sol, int *pa, int *pb)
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
            
            int i = seq[pi];
            int j = seq[pj];
            int iSucc = seq[piSucc];
            int jSucc = seq[pjSucc];

            double delta = 
                (Cost(inst, i, j) + Cost(inst, iSucc, jSucc)) -
                (Cost(inst, i, iSucc) + Cost(inst, j, jSucc));
            if(delta < bestDelta)
            {
                bestDelta = delta;
                *pa = pi;
                *pb = pj;
            }
        }
        piSucc = pi;
    }
    return bestDelta;
}
// apply the 2-opt move with the given parameters
void Apply2OPTMove(Solution *sol, int pa, int pb, double delta)
{
    int *seq = sol->Seq;
    
    pa += 1;
    while(pb - pa > 0)
    {
        int tmp = seq[pa];
        seq[pa] = seq[pb];
        seq[pb] = tmp;
        pa++;
        pb--;
    }

    sol->Cost += delta;
}

/* ------------------------------------------ KICKS ------------------------------------------ */


//this take 3 random nodes and swap them in circular fashion
// Edge 1 start -> Edge 2 end
// Edge 2 start -> Edge 3 end  
// Edge 3 start -> Edge 1 end
void Kick3opt(const Instance *inst, Solution *sol, unsigned int *rand)
{
    int n = inst->NodeCount;
    int *seq = sol->Seq;
    
    TSP_ASSERT(DBG_LOW, n >= 4, "3-opt kick requires at least 4 nodes to be effective!");

    // Pick 3 distinct edge positions p where edge is seq[p] -> seq[(p+1)%n].
    int p[3];
    p[0] = Rand(rand) % n;
    do { p[1] = Rand(rand) % n; } while (p[1] == p[0]);
    do { p[2] = Rand(rand) % n; } while (p[2] == p[0] || p[2] == p[1]);

    // Sort ascending to define a clockwise order on the tour representation.
    if (p[0] > p[1]) { int t = p[0]; p[0] = p[1]; p[1] = t; }
    if (p[1] > p[2]) { int t = p[1]; p[1] = p[2]; p[2] = t; }
    if (p[0] > p[1]) { int t = p[0]; p[0] = p[1]; p[1] = t; }
    TSP_ASSERT(DBG_LOW, p[0] < p[1] && p[1] < p[2], "3-opt kick edge positions not distinct or not sorted!");
    
    int a = seq[p[0]];
    int c = seq[p[1]];
    int e = seq[p[2]];

    int b = seq[p[0] + 1];
    int d = seq[p[1] + 1];
    int f = seq[(p[2] + 1) % n]; // loop around
    
    // Swap contiguous blocks [b..c] and [d..e]: this keeps internal arcs unchanged,
    // so only the three cut arcs change and the 3-opt delta formula stays valid.
    int tempSize = (p[2] - p[0]);
    int *temp = (int*) malloc(tempSize * sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, temp, "Out of memory!");
    
    int t = 0;
    for(int i = p[1] + 1; i != p[2] + 1; i++) // d -> e 
        temp[t++] = seq[i]; 
    for(int i = p[0] + 1; i != p[1] + 1; i++) // b -> c
        temp[t++] = seq[i];

    for(int i = 0; i < t; i++)
        seq[p[0] + i + 1] = temp[i];
    //update cost
    sol->Cost +=
        (Cost(inst, a, d) + Cost(inst, c, f) + Cost(inst, e, b)) -
        (Cost(inst, a, b) + Cost(inst, c, d) + Cost(inst, e, f));
    free(temp);

    TSP_ASSERT(DBG_HIGH, AssertTour(*sol, inst), "Tour was broken during a 3-opt kick");
}


// Perform one random 2-opt move by exchanging two non-adjacent edges.
void Kick2opt(const Instance *inst, Solution *sol, unsigned int *rand)
{
    int n = inst->NodeCount;
    int *seq = sol->Seq;
    
    TSP_ASSERT(DBG_LOW, n >= 4, "2-opt kick requires at least 4 nodes to be effective!");

    // Pick two non-adjacent edges (a,a+1) and (b,b+1) with a < b.
    // Keep a in [0, n-2] so a+1 is always a valid linear index.
    int a, b;
    do
    {
        a = Rand(rand) % (n - 1);
        b = a + 1 + Rand(rand) % (n - a - 1);
    }
    while(b == a + 1 || (a == 0 && b == n - 1));

    int aNode     = seq[a];
    int aNextNode = seq[a + 1];
    int bNode     = seq[b];
    int bNextNode = seq[(b + 1) % n];

    double delta =
        (Cost(inst, aNode, bNode) + Cost(inst, aNextNode, bNextNode)) -
        (Cost(inst, aNode, aNextNode) + Cost(inst, bNode, bNextNode));

    
    Apply2OPTMove(sol, a, b, delta);
    TSP_ASSERT(DBG_HIGH, AssertTour(*sol, inst), "Tour was broken during a 2-opt kick");
}

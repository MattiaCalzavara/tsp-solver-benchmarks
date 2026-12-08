#include "debug.h"
#include "utilities.h"


bool AssertTour(Solution sol, const Instance *inst)
{
    double cost = 0.0;
    int n         = inst->NodeCount;
    
    if(sol.Cost == INFINITY) // infinity is a valid null solution
        return true;

    // Allocates an array of 64-bit integers that will act as a bitset.
    // Each bit represents a node: 0 = unvisited, 1 = visited.
    Bitset bitset = Bitset_Create(n);
    TSP_ASSERT(DBG_ALWAYS, bitset, "Out of memory!");


    // Check whether there are no cycles and all nodes indices are valid 
    // Initializes 'j' (the previous node) with the last node of the tour
    int j = sol.Seq[n - 1]; // node j is the node before i
    if(j >= n)
    {
        TSP_LOG(LOG_ERROR, "Invalid node, out of bound [0, %d], j=%d", n - 1, j);
        Bitset_Destroy(bitset);
        return false;
    }

    // Iterates through all nodes in the order they are visited (Sol.Seq)
    for(int p = 0; p < n; p++)
    {
        int i = sol.Seq[p];
        // Calculates the array chunk and the bit offset for node i 
        // node index is valid.
        //  node has NOT already been visited  
        if(i >= n)
        {
            TSP_LOG(LOG_INFO, "Invalid node, out of bound [0, %d], i = %d", n - 1, i);
            Bitset_Destroy(bitset);
            return false;
        }
        if(Bitset_Get(bitset, i))
        {
            TSP_LOG(LOG_INFO, "Node visited twice");
            Bitset_Destroy(bitset);
            return false;
        }
    
        Bitset_Set(bitset, i); // set visited
        cost += Cost(inst, i, j);
        j = i;
    }
    
    Bitset_Destroy(bitset);

    // check cost correctness
    if(!Equal(sol.Cost, cost))
    {
        TSP_LOG(LOG_INFO, "Wrong cost! found = %.3f, real = %.3f", sol.Cost, cost);
        return false;
    }
    return true;
}
bool AssertTour_Succ(int *succ, double cost, const Instance *inst)
{
    int n = inst->NodeCount;
    
    if(cost == INFINITY) // infinity is a valid null solution
        return true;

    // Allocates an array of 64-bit integers that will act as a bitset.
    // Each bit represents a node: 0 = unvisited, 1 = visited.
    Bitset bitset = Bitset_Create(n);
    TSP_ASSERT(DBG_ALWAYS, bitset, "Out of memory!");

    double computedCost = 0.0;
    
    // We can start tracking the cycle from node 0. 
    // A valid TSP tour must contain node 0 and form a single cycle.
    int curr = 0; 

    // Traverse the successor graph for exactly n steps
    for(int p = 0; p < n; p++)
    {
        // Check if the current node is within valid bounds
        if(curr < 0 || curr >= n)
        {
            TSP_LOG(LOG_ERROR, "Invalid node, out of bound [0, %d], curr=%d", n - 1, curr);
            Bitset_Destroy(bitset);
            return false;
        }

        // Check if the node has already been visited (detects premature cycles / subtours)
        if(Bitset_Get(bitset, curr))
        {
            TSP_LOG(LOG_ERROR, "Node %d visited twice before completing full tour (subtour detected)", curr);
            Bitset_Destroy(bitset);
            return false;
        }

        // Mark current node as visited
        Bitset_Set(bitset, curr);

        // Get the next node from the successor array
        int next = succ[curr];

        // Ensure the successor is also within bounds before calculating cost
        if(next < 0 || next >= n)
        {
            TSP_LOG(LOG_ERROR, "Invalid successor node, out of bound [0, %d], next_node=%d", n - 1, next);
            Bitset_Destroy(bitset);
            return false;
        }

        // Accumulate cost and move to the next node
        computedCost += Cost(inst, curr, next);
        curr = next;
    }

    // After exactly n steps, a valid tour must return to the starting node.
    if(curr != 0)
    {
        TSP_LOG(LOG_ERROR, "Tour does not form a closed cycle covering all nodes.");
        Bitset_Destroy(bitset);
        return false;
    }

    Bitset_Destroy(bitset);

    // Check cost correctness
    if(!Equal(cost, computedCost))
    {
        TSP_LOG(LOG_ERROR, "Wrong cost! found = %.3f, real = %.3f", cost, computedCost);
        return false;
    }

    return true;
}

void PrintInstance(const Instance *inst)
{
    if (inst->NodeCount == 0 || !inst->Coords)
    {
        TSP_LOG(LOG_WARN, "Instance is empty or not loaded.");
        return;
    }

    TSP_LOG(LOG_INFO, " ");
    TSP_LOG(LOG_INFO,"----------- Instance Information -----------");
    const char *dl;
    switch (DEBUG_LEVEL) 
    {
    case DBG_LOW: dl = "Low"; break;
    case DBG_MID: dl = "Medium"; break;
    case DBG_HIGH: dl = "High"; break;
    default: dl = "None"; break;
    }

    TSP_LOG(LOG_INFO, "Debug level = %s", dl);
    TSP_LOG(LOG_INFO,"Total nodes loaded: %d", inst->NodeCount);

    // Print the first node (Index 0 in C, ID 1 in TSPLIB)
    TSP_LOG(LOG_INFO,"First node  [ID=1]: (%.2f, %.2f)", 
           inst->Coords[0].X, inst->Coords[0].Y);

    // Print the second node just to be sure
    if (inst->NodeCount > 1) 
    {
        TSP_LOG(LOG_INFO,"Second node [ID=2]: (%.2f, %.2f)", 
               inst->Coords[1].X, inst->Coords[1].Y);
    }

    // Print the last node
    int last_idx = inst->NodeCount - 1;
    TSP_LOG(LOG_INFO,"Last node   [ID=%d]: (%.2f, %.2f)", 
           inst->NodeCount, inst->Coords[last_idx].X, inst->Coords[last_idx].Y);
    TSP_LOG(LOG_INFO,"Time limit: %d", inst->TimeLimit);
    TSP_LOG(LOG_INFO, "Seed      : %u", inst->Rand);

    TSP_LOG(LOG_INFO,"--------------------------------------------");
    TSP_LOG(LOG_INFO, " ");
}

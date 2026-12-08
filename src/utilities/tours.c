#include "utilities.h"
#include "debug.h"

void Succ2Seq(int *seq, const int *succ, int n)
{
    int i = 0;
    for (int p = 0; p < n; p++) 
    {
        seq[p] = i;
        i = succ[i];
    }
}

// Note: Both iX2Seq and iX2Succ convert a fractional solution to a tour representation, but they serve different purposes:
// - iX2Succ creates a successor list, which is useful for quickly identifying subtours and their components, as well as for patching solutions in the candidate callback.
// - iX2Seq creates a sequence of nodes, which is useful for evaluating the cost of the solution and for updating the incumbent solution when a better one is found.
void X2Seq(int *seq, double *x, int n)
{
    int curr = 0;
    int prev = -1;
    
    for (int p = 0; p < n; p++) 
    {
        seq[p] = curr;
        
        // Find the neighbor that is NOT the node we just came from
        for (int j = 0; j < n; j++) 
        {
            if (curr != j && j != prev && x[XPos(curr, j, n)] > 0.5) 
            {
                prev = curr;
                curr = j;
                break;
            }
        }
    }
}
void Seq2X(double *x, const int *seq, int n)
{
    int vars = Edges(n);
    for(int e = 0; e < vars; e++)
        x[e] = 0.0;

    int i = seq[n - 1];
    for(int p = 0; p < n; p++)
    {
        int j = seq[p];
        x[XPos(i, j, n)] = 1.0;

        i = j;
    }
}
void X2Succ(int *succ, const double *x, int n)
{
    // Init to unvisited 
    for (int i = 0; i < n; i++) 
        succ[i] = -1;


    for (int start = 0; start < n; start++) 
    {
        if (succ[start] != -1) continue; // Node already processed in a previous cycle

        int prev = -1;
        int i    = start;

        // Walk the undirected edges to form a directed cycle
        do 
        {
            int next = -1;
            
            for (int j = 0; j < n; j++) 
            {
                // Find a neighbor that is connected AND is NOT the node we just left
                if (i != j && j != prev && x[XPos(i, j, n)] > 0.5) 
                {
                    next = j;
                    break; 
                }
            }
            TSP_ASSERT(DBG_LOW, next != -1, "Invalid value of next!");

            // Assign the successor and step forward
            succ[i] = next;
            prev = i;
            i = next;

        } while (i != start); // untill the cycle is connected 
    }
}
void Seq2IndVal(int *ind, double *val, const int *seq, int n)
{
    int j = seq[n - 1];
    for (int k = 0; k < n; k++)
    {
        int i = seq[k];
        ind[k] = XPos(i, j, n);
        val[k] = 1.0;

        j = i;
    }
}

double TourCost(int *seq, const Instance *inst)
{
    double cost = 0.0;
    for (int j = 0; j < inst->NodeCount - 1; j++)
        cost += Cost(inst, seq[j], seq[j + 1]);
    return cost + Cost(inst, seq[inst->NodeCount - 1], seq[0]); // closing edge
}
double PartialTourCost(const int *seq, const Instance *inst, int n)
{
    TSP_ASSERT(DBG_LOW, n <= inst->NodeCount, "Invalid partial n value, must be in [0,%d] n=%d", inst->NodeCount, n);
    double cost = 0.0;
    for (int j = 0; j < n - 1; j++)
        cost += Cost(inst, seq[j], seq[j + 1]);
    return cost + Cost(inst, seq[n - 1], seq[0]); // Closing edge
}

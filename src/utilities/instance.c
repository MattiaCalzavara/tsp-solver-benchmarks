#include "tsp-internal.h"
#include "debug.h"
#include "utilities.h"


static void iInitializeCostMatrix(Instance *inst)
{
    TSP_ASSERT(DBG_LOW, inst && inst->Coords && inst->NodeCount > 0, "Invalid instance");


    int n = inst->NodeCount;
    inst->DistanceMatrix = (double *)realloc(inst->DistanceMatrix, n * n * sizeof(double));
    TSP_ASSERT(DBG_ALWAYS, inst->DistanceMatrix, "Failed to allocate memory for distance matrix");

    for (int i = 0; i < n; i++)
    {
        for (int j = 0; j < n; j++)
        {
            // NOTE: The EUC_2D distance standard require INT distance
            inst->DistanceMatrix[i * n + j] = IntDist(inst->Coords[i], inst->Coords[j]);
        }
    }
}

void Instance_SetCoords(Instance *inst, const Point *coords, int n)
{
    TSP_ASSERT(DBG_LOW, n > 0, "Invalid count [n=%d]", n);

    size_t size = (size_t)n * sizeof(Point);
    inst->Coords = realloc(inst->Coords, size);
    TSP_ASSERT(DBG_ALWAYS, inst->Coords, "Out of memory!");

    memcpy(inst->Coords, coords, size);
    inst->NodeCount = n;

    iInitializeCostMatrix(inst);
}
void Instance_Destroy(Instance *inst)
{
    free(inst->Coords);
    free(inst->DistanceMatrix);
    Solution_Destroy(&inst->BestSol);
}
void Instance_Clear(Instance *inst)
{
    Solution_Destroy(&inst->BestSol);
    free(inst->Coords); 
    free(inst->DistanceMatrix);

    *inst = INSTANCE_INIT;
}
void Instance_ClearBestSolution(Instance *inst)
{
    free(inst->BestSol.Seq);

    inst->BestSol.Seq  = NULL;
    inst->BestSol.Cost = INFINITY;
}
bool Instance_UpdateSolution_Move(Instance *inst, Solution *sol)
{
    TSP_ASSERT(DBG_LOW, inst, "Null instance!");

    if(LowerThan(sol->Cost, inst->BestSol.Cost))
    {
        TSP_LOG(LOG_INFO, "Solution updated [old=%f,new=%f]", inst->BestSol.Cost, sol->Cost);
        Instance_ClearBestSolution(inst);
        inst->BestSol = *sol;
        sol->Seq = NULL;

        // Check if the solution is correct.
        TSP_ASSERT(DBG_LOW, AssertTour(inst->BestSol, inst), "Failed to validate incumbent solution!");
        return true;
    }
    return false;
}

bool Instance_UpdateSolution_Copy(Instance *inst, Solution sol)
{
    TSP_ASSERT(DBG_LOW, inst, "Null instance!");
    TSP_ASSERT(DBG_LOW, sol.Seq != NULL, "sol.Seq NULL!");
    
    if(inst->BestSol.Seq == sol.Seq)
        return false;

    if(LowerThan(sol.Cost, inst->BestSol.Cost))
    {
        TSP_LOG(LOG_INFO, "Solution updated [old=%f,new=%f]", inst->BestSol.Cost, sol.Cost);
        
        if(!inst->BestSol.Seq) // Maybe uninitialized
        {
            inst->BestSol.Seq = (int*)malloc(inst->NodeCount * sizeof(int));
            TSP_ASSERT(DBG_ALWAYS, inst->BestSol.Seq, "Out of memory while allocating solution permutation buffer!");
        }

        memcpy(inst->BestSol.Seq, sol.Seq, sizeof(int) * inst->NodeCount);
        inst->BestSol.Cost = sol.Cost;

        // Check if the solution is correct.
        TSP_ASSERT(DBG_LOW, AssertTour(inst->BestSol, inst), "Failed to validate incumbent solution!");
        return true;
    }
    return false;
}
void Instance_CreateRandomCoords(Instance *inst, double maxCoord)
{
    TSP_ASSERT(DBG_LOW, inst, "Null instance");

    int n = inst->NodeCount;
    TSP_ASSERT(DBG_LOW, n != 0, "Node count not specified!");

    inst->Coords = (Point *)realloc(inst->Coords, n * sizeof(Point));
    TSP_ASSERT(DBG_ALWAYS, inst->Coords, "Failed to allocate memory for coordinates");

    for (int i = 0; i < n; i++)
    {
        inst->Coords[i].X = ((double)Rand(&inst->Rand) / TSP_RAND_MAX) * maxCoord;
        inst->Coords[i].Y = ((double)Rand(&inst->Rand) / TSP_RAND_MAX) * maxCoord;
    }
    iInitializeCostMatrix(inst);

#if LOG_LEVEL >= LOG_INFO
    PrintInstance(inst);
#endif
}

TSPError Instance_ParseTSPFile(Instance *inst) 
{
    TSP_ASSERT(DBG_LOW, inst, "Null instance received!");
    TSP_ASSERT(DBG_LOW, inst->InputFile, "No input file specified!");

    FILE *file = fopen(inst->InputFile, "r");
    if(!file)
    {
        TSP_LOG(LOG_ERROR, "Cannot open file %s", inst->InputFile);
        return TSP_INVALID_INPUT_FILEPATH;
    }

    char line[256];
    inst->NodeCount = 0;
    bool is_coord_section = false;

    // 1. Read the header to find the dimension (DIMENSION)
    while (fgets(line, sizeof(line), file)) 
    {
        if (strncmp(line, "DIMENSION", 9) == 0) 
        {
            char *colon = strchr(line, ':');
            if (colon) 
                inst->NodeCount = atoi(colon + 1);
        }
        // Find the start of the coordinates section
        if (strncmp(line, "NODE_COORD_SECTION", 18) == 0) 
        {
            is_coord_section = true;
            break;
        }
    }

    TSP_ASSERT(DBG_ALWAYS, inst->NodeCount != 0 && is_coord_section, "Insufficient memory for coordinates."); 

    // 2. Allocate memory for coordinates using the Point structure
    inst->Coords = (Point *)calloc(inst->NodeCount, sizeof(Point));
    TSP_ASSERT(DBG_ALWAYS, inst->Coords, "Insufficient memory for coordinates."); 

    // 3. Read the coordinates
    int count = 0;
    while (fgets(line, sizeof(line), file) && count < inst->NodeCount) 
    {
        if (strncmp(line, "EOF", 3) == 0) break;

        int id;
        double x, y;
        // Extract the ID and the X, Y coordinates
        if (sscanf(line, "%d %lf %lf", &id, &x, &y) == 3) 
        {
            // TSPLIB uses IDs starting from 1, C arrays start from 0
            if (id > 0 && id <= inst->NodeCount) 
            {
                inst->Coords[id - 1].X = x;
                inst->Coords[id - 1].Y = y;
                count++;
            }
        }
    }

    fclose(file);
    
    TSP_LOG(LOG_INFO, "Loaded %d cities from file %s.", inst->NodeCount, inst->InputFile);

    iInitializeCostMatrix(inst);
    return TSP_OK;
}

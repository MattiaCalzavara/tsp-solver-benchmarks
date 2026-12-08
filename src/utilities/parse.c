#include "utilities.h"
#include "debug.h"

#define OPT_FILE_EXT ".opt.tour"
int ParseOPTFile(Solution *optSol, const Instance *inst)
{
    TSP_ASSERT(DBG_LOW, inst->InputFile, "No input file specified!");
    TSP_ASSERT(DBG_ALWAYS, strlen(inst->InputFile) < 256, "Input file name exceeds the maximum of 256 characters!");

    char optFilename[256];
    memset(optFilename, 0, sizeof(optFilename));
    
    strncpy(optFilename, inst->InputFile, sizeof(optFilename) - strlen(OPT_FILE_EXT) - 1);
    char *ext = strstr(optFilename, ".tsp");
    if (ext) 
        strcpy(ext, OPT_FILE_EXT);

    FILE *file = fopen(optFilename, "r");
    if(!file)
        return OPT_PARSE_NOT_FOUND;
    
    TSP_LOG(LOG_INFO, "Found optimal tour file: %s. Plotting the optimal path.", optFilename);
    
    optSol->Seq = (int *)realloc(optSol->Seq, inst->NodeCount * sizeof(int));
    TSP_ASSERT(DBG_ALWAYS, optSol->Seq, "Failed to allocate memory for optimal tour plot");

    char line[256];
    bool inTourSection = false;

    // Find TOUR_SECTION
    while (fgets(line, sizeof(line), file))
    {
        if (strncmp(line, "TOUR_SECTION", strlen("TOUR_SECTION")) == 0)
        {
            inTourSection = true;
            break;
        }
    }

    // Read the optimal sequence
    if (inTourSection)
    {
        int count = 0;
        int node;
        while (fscanf(file, "%d", &node) == 1 && node != -1 && count < inst->NodeCount)
        {
            optSol->Seq[count] = node - 1;
            count++;
        }
    }
    else
    {
        Solution_Clear(optSol);
        fclose(file);
        return OPT_PARSE_FORMAT_ERROR;
    }
    
    // Compute cost
    optSol->Cost = 0.0;
    int j = optSol->Seq[inst->NodeCount - 1];
    for (int p = 0; p < inst->NodeCount; p++)
    {
        int i = optSol->Seq[p];
        optSol->Cost += Cost(inst, i, j);
        
        j = i;
    } 

    fclose(file);
    return OPT_PARSE_OK;
}


#include "debug.h"
#include "tsp.h"
#include "tsp-internal.h"
#include "utilities.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static void iParseCommandLine(Instance *inst, int argc, char **argv);
static void iPrintHelpMenu();

int main(int argc, char **argv) 
{
    Instance inst = INSTANCE_INIT;

    if (argc < 2) {
        iPrintHelpMenu();
        exit(1);
    }

    InitPlotSystem();
    SetOSInterrupt(&inst);
    iParseCommandLine(&inst, argc, argv);

    TSPError err = Solve(&inst);
        
    if(inst.Use2OPT)
    {
        TSP_LOG(LOG_INFO, "Applying final 2 opt improvements");
        inst.TimeLimit += 1; // Give the program just one more second
        Improve2OPT(&inst, &inst.BestSol);
    }

    if(!err)
    {
        TSP_LOG(LOG_INFO, "No error during computation, plotting solution!");
        if(inst.InputFile) // check whether it matches the optimal solution
        {
            Solution optSol = SOLUTION_INIT;
            ParseOPTFile(&optSol, &inst);

            if(!Equal(optSol.Cost, inst.BestSol.Cost))
            {
                TSP_LOG(LOG_WARN, "Application did not find the optimal tour!");
                TSP_IFPLOTTING(PlotTour(inst.Coords, &optSol, &inst.BestSol, inst.NodeCount));
            }
            else
            {
                TSP_LOG(LOG_INFO, "Application did find the optimal tour!");
                TSP_IFPLOTTING(PlotTour(inst.Coords, &inst.BestSol, NULL, inst.NodeCount));
            }
        }
        else TSP_IFPLOTTING(PlotTour(inst.Coords, &inst.BestSol, NULL, inst.NodeCount));

    } 
    else 
    {
        switch(err)
        {
        case TSP_TIME_LIMIT: TSP_LOG(LOG_ERROR, "Solution was not found due too time limit constraints"); break;
        case TSP_NO_CPLEX:   TSP_LOG(LOG_ERROR, "CPLEX license was not provided during compilation"); break;
        case TSP_INVALID_INPUT_FILEPATH: TSP_LOG(LOG_ERROR, "Invalid file path, could not open file"); break;
        default: TSP_LOG(LOG_ERROR, "There was an error during computation [error=%d]", err);
        }
    }
    

    // print for performance profilLoop Typo e
    printf("FINAL_COST: %f\n", inst.BestSol.Cost);

    Instance_Destroy(&inst);
    QuitPlotSystem();
    RestoreOSInterrupt();

    return err;
}

static void iPrintHelpMenu() 
{
    printf("USAGE : \n"
           "\ttsp [options]\n\n"
           "OPTIONS:\n"
           "\t-l / --time-limit <number> = Specify the execution time limit in "
           "seconds.\n"
           "\t-f / --file <path-to-file>    = Specify the input file path.\n"
           "\t-h / --help                   = Print this page and exit.\n"
           "\t-s / --seed <seed>            = Set random instance generation seed.\n"
           "\t-c / --count <n>              = Set the number of randon inscances.\n"
           "\t-o / --2opt                   = Enable 2-OPT optimization.\n"
           "\t-t / --max-threads <threads>  = Set the maximum number of threads to use during execution, default value is -1 which means all available processors.\n"
           "\t-r / --refine [REFINE OPTIONS...]  Refine the final solution, by default it is disabled.\n"
           "\t\tvns <kick-t> <cmin> <cmax>      = Use Variable Neighbor Search (VNS) with specified kick type (2opt, 3opt), cmin and cmax. Default is 3opt, 0.5, 3.\n"
           "\t\ttabu <mode*> <min*> <max*> <T*> = Use Tabu Search with modes: steps, fixed, zigzag, intensify. Default is: steps 0.05 0.95 100.\n"
           "\t\thardfix     / hf                = Use Hard Fixing.\n"
           "\t\tlocalbranch / lb                = Use Local Branch.\n"
           "\t-m / --mode [MODE OPTIONS...] \n = Set the solver method\n"
           "\tMODE OPTIONS:\n"
           "\t\tnn  / nearest-neighbor                   = Use Nearest Neighbor.\n"
           "\t\tmnn / multistart-nearest-neighbor        = Use Multistart Nearest Neighbor.\n"
           "\t\tem  / extra-milage <init*>               = Use Extra Milage with specific initialization {rand, dist, hull}, default is rand.\n"
           "\t\tag  / alpha-grasp <alpha*> <iter>        = Use Alpha GRASP, default alpha is 0.1, iter is 100.\n"
           "\t\tkg  / k-grasp <k*> <p*> <iter>           = Use K-GRASP, default K is 3, p is 0.1, iter is 100.\n"
           "\t\tg   / genetic <gc*> <gs*> <g*>           = Use a genetic algorithm, options are: group count, group size and generations. Default is 32, 50, 100\n"
           "\t\tb   / bender <max-rel-depth> <patch>     = Use Bender's algorithm with specified maximum relaxation depth and patch mode {quick , exact}. Default is 2, exact.\n");
}
static void iParseCommandLine(Instance *inst, int argc, char **argv) 
{
    TSP_LOG(LOG_INFO, "Running %s with %d parameters.", argv[0], argc - 1);

    for (int p = 1; p < argc; p++) 
    {
        char *opt = argv[p];

        if (!strcmp(opt, "-l") || !strcmp(opt, "--time-limit")) 
        {
            char *limit = argv[p + 1];
            if(limit[0] == '-')
                continue;
            p += 1;

            int t = atoi(limit);
            if(t > 0)
                inst->TimeLimit = t;
        } 
        else if (!strcmp(opt, "-f") || !strcmp(opt, "--file")) 
        {
            inst->InputFile = argv[++p];
        } 
        else if (!strcmp(opt, "-h") || !strcmp(opt, "--help")) 
        {
            iPrintHelpMenu();
            exit(0);
        } 
        else if (!strcmp(opt, "-s") || !strcmp(opt, "--seed")) 
        {
            char *seed = argv[p + 1];
            if(seed[0] == '-')
                continue;
            p += 1;
            inst->Rand = SetRand((unsigned int)atoi(seed));
        } 
        else if (!strcmp(opt, "-c") || !strcmp(opt, "--count")) 
        {
            char *count = argv[p + 1];
            if(count[0] == '-')
                continue;
            p += 1;
            inst->NodeCount = atoi(count);
        } 
        else if (!strcmp(opt, "-o") || !strcmp(opt, "--2opt")) 
            inst->Use2OPT = true;
        else if (!strcmp(opt, "-t") || !strcmp(opt, "--max-threads"))
        {
            if(p + 1 >= argc)
            {
                TSP_LOG(LOG_WARN, "No max thread parameter, setting default -1");
                break;
            }
            char *param = argv[p + 1];
            if(param[0] == '-')
            {
                TSP_LOG(LOG_WARN, "No max thread parameter, setting default -1");
                continue;
            }
            p++;

            int threads = -1;
            sscanf(param, "%d", &threads);
            if(threads == 0 || threads < -1)
                threads = -1;
            inst->MaxThreads = threads;
        }
        else if (!strcmp(opt, "-r") || !strcmp(opt, "--refine"))
        {
            if(p + 1 >= argc)
            {
                TSP_LOG(LOG_WARN, "No refine method specified, setting to default (none)");
                break;
            }
            char *mode = argv[p + 1];
            if(mode[0] == '-')
                continue;
            p += 1;
            if(!strcmp(mode, "vns"))
            {
                inst->Refinement.Type = REFINEMENT_VNS;
                inst->Refinement.VNS.KickType = KICK_3OPT;
                inst->Refinement.VNS.CMin = .5f;
                inst->Refinement.VNS.CMax = 3.f;

                if(p + 1 >= argc)
                    break;
                char *param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p++;
                if(!strcmp(param, "2opt"))
                    inst->Refinement.VNS.KickType = KICK_2OPT;
                else if(strcmp(param, "3opt"))
                    TSP_LOG(LOG_WARN, "Invalid vns parameter type [type=%s]", param);
                
                if(p + 1 >= argc)
                    break;
                param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p++;
                float c = 0.f;
                sscanf(param, "%f", &c);
                if(c == 0.f || c <= 0.f)
                    TSP_LOG(LOG_WARN, "Invalid vns parameter cmin [cmin=%s]", param);
                else 
                    inst->Refinement.VNS.CMin = c;
                
                if(p + 1 >= argc)
                    break;
                param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p++;
                c = 0.f;
                sscanf(param, "%f", &c);
                if(c == 0.f || c <= 0.f)
                    TSP_LOG(LOG_WARN, "Invalid vns parameter cmax [cmax=%s]", param);
                else 
                    inst->Refinement.VNS.CMax = c;
            }
            else if(!strcmp(mode, "tabu"))
            {
                inst->Refinement.Type = REFINEMENT_TABU_SEARCH;
                inst->Refinement.TabuSearch.Mode    = TABUSEARCH_STEPS;
                inst->Refinement.TabuSearch.MinTenure = 0.05;
                inst->Refinement.TabuSearch.MaxTenure = 0.95;
                inst->Refinement.TabuSearch.Period  = 100;
                
                if(p + 1 >= argc)
                    break;
                char *param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p++;
                if(!strcmp(param, "steps"))
                    inst->Refinement.TabuSearch.Mode = TABUSEARCH_STEPS;
                else if(!strcmp(param, "fixed"))
                    inst->Refinement.TabuSearch.Mode = TABUSEARCH_FIXED;
                else if(!strcmp(param, "zigzag"))
                    inst->Refinement.TabuSearch.Mode = TABUSEARCH_ZIGZAG;
                else if(!strcmp(param, "intensify"))
                    inst->Refinement.TabuSearch.Mode = TABUSEARCH_INTENSIFICATION;
                else 
                    TSP_LOG(LOG_WARN, "Invalid tabu search mode [mode=%s]", param);


                if(p + 1 >= argc)
                    break;
                param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p++;

                float val = 0;
                sscanf(param, "%f", &val);
                if(val < 0 || val > 1)
                    TSP_LOG(LOG_WARN, "Invalid tabu search min size [size=%f]", val);
                else
                    inst->Refinement.TabuSearch.MinTenure = val;
                
                if(p + 1 >= argc)
                    break;
                param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p++;

                sscanf(param, "%f", &val);
                if(val < 0 || val > 1)
                    TSP_LOG(LOG_WARN, "Invalid tabu search max size [size=%f]", val);
                else
                    inst->Refinement.TabuSearch.MaxTenure = val;
                
                if(p + 1 >= argc)
                    break;
                param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p++;    
                int period = 0;
                sscanf(param, "%d", &period);
                if(val < 0)
                    TSP_LOG(LOG_WARN, "Invalid tabu search period [size=%d]", period);
                else
                    inst->Refinement.TabuSearch.Period = period;
            }
            else if(!strcmp(mode, "hardfix") || !strcmp(mode, "hf"))
                inst->Refinement.Type = REFINEMENT_HARD_FIX;
            else if(!strcmp(mode, "localbranch") || !strcmp(mode, "lb"))
            {
                inst->Refinement.Type = REFINEMENT_LOCAL_BRANCH;
                inst->Refinement.LocalBranch.K = 10;
                inst->Refinement.LocalBranch.Steps = 10;
                    
                if(p + 1 >= argc)
                    break;
                char *param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p += 1;

                sscanf(param, "%d", &inst->Refinement.LocalBranch.K);
                if (inst->Refinement.LocalBranch.K <= 0)
                {
                    TSP_LOG(LOG_WARN, "Invalid parameter k=%d, setting it to default k = 10", inst->Refinement.LocalBranch.K);
                    inst->Refinement.LocalBranch.K = 10;
                }
                
                if(p + 1 >= argc)
                    break;
                param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p += 1;
                sscanf(param, "%d", &inst->Refinement.LocalBranch.Steps);
                if (inst->Refinement.LocalBranch.Steps <= 0)
                {
                    TSP_LOG(LOG_WARN, "Invalid parameter k=%d, setting it to default k = 10", inst->Refinement.LocalBranch.Steps);
                    inst->Refinement.LocalBranch.Steps = 10;
                }
            }
            else TSP_LOG(LOG_WARN, "Unknown refinement method: %s", mode);
        }
        else if (!strcmp(opt, "-m") || !strcmp(opt, "--mode")) 
        {
            char *mode = argv[p + 1];
            
            if (mode[0] == '-') // next param is an option 
                continue; // ignore 
            p += 1;
                
            if(!strcmp(mode, "nearest-neighbor") || !strcmp(mode, "nn"))
            {
                inst->Solver.Type = SOLVER_NEAREST_NEIGHBOR;
            }
            else if(!strcmp(mode, "multistart-nearest-neighbor") || !strcmp(mode, "mnn"))
            {
                inst->Solver.Type = SOLVER_MULTISTART_NEAREST_NEIGHBOR;
            }
            else if(!strcmp(mode, "extra-milage") || !strcmp(mode, "em"))
            {
                inst->Solver.Type            = SOLVER_EXTRA_MILAGE;
                inst->Solver.ExtraMilageInit = EXTRA_MILEAGE_INIT_RAND;
                
                if(p + 1 >= argc)
                    break;
                char *init = argv[p + 1];
                if(init[0] == '-')
                    continue;
                p += 1;

                if (!strcmp(init, "rand") || !strcmp(init, "r"))
                    inst->Solver.ExtraMilageInit = EXTRA_MILEAGE_INIT_RAND;
                else if (!strcmp(init, "dist") || !strcmp(init, "d"))
                    inst->Solver.ExtraMilageInit = EXTRA_MILEAGE_INIT_MOST_DISTANT;
                else if (!strcmp(init, "hull") || !strcmp(init, "h"))
                    inst->Solver.ExtraMilageInit = EXTRA_MILEAGE_INIT_CONVEX_HULL;
                else 
                    TSP_LOG(LOG_WARN, "Invalid extra milage initialization method [init=%s]\n", init);

            }
            else if(!strcmp(mode, "k-grasp") || !strcmp(mode, "kg"))
            {
                inst->Solver.Type   = SOLVER_KGRASP;
                inst->Solver.Grasp.K = 3;
                inst->Solver.Grasp.Prob = 0.1;
                inst->Solver.Grasp.MaxIterations = 100;
                
                if(p + 1 >= argc)
                    break;
                char *kstr = argv[p + 1];
                if(kstr[0] == '-')
                    continue;
                p += 1;
                sscanf(kstr, "%d", &inst->Solver.Grasp.K);
                if(inst->Solver.Grasp.K <= 0)
                {
                    TSP_LOG(LOG_WARN, "Invalid grasp K value! [k=%d]", inst->Solver.Grasp.K);
                    inst->Solver.Grasp.K = 3;
                }
                
                if(p + 1 >= argc)
                    break;
                char *pstr = argv[p + 1];
                if(pstr[0] == '-')
                    continue;
                p += 1;
                sscanf(pstr, "%f", &inst->Solver.Grasp.Prob);
                if(inst->Solver.Grasp.Prob < 0 || inst->Solver.Grasp.Prob > 1)
                {
                    TSP_LOG(LOG_WARN, "Invalid grasp prob value! [prob=%f]", inst->Solver.Grasp.Prob);
                    inst->Solver.Grasp.Prob = 0.1;
                }
                
                if(p + 1 >= argc)
                    break;
                char *mistr = argv[p + 1];
                if(mistr[0] == '-')
                    continue;
                p += 1;
                sscanf(mistr, "%d", &inst->Solver.Grasp.MaxIterations);
                if(inst->Solver.Grasp.MaxIterations <= 0)
                {
                    TSP_LOG(LOG_WARN, "Invalid grasp max iteration value! [i=%d]", inst->Solver.Grasp.MaxIterations);
                    inst->Solver.Grasp.MaxIterations = 100;
                }
            }
            else if(!strcmp(mode, "alpha-grasp") || !strcmp(mode, "ag"))
            {
                inst->Solver.Type       = SOLVER_AGRASP;
                inst->Solver.Grasp.Alpha = .1f;
                inst->Solver.Grasp.MaxIterations = 100;
                
                if(p + 1 >= argc)
                    break;
                char *astr = argv[p + 1];
                if(astr[0] == '-')
                    continue;
                p += 1;
                sscanf(astr, "%lf", &inst->Solver.Grasp.Alpha);
                if(inst->Solver.Grasp.Alpha <= 0)
                {
                    TSP_LOG(LOG_WARN, "Invalid grasp K value! [alpha=%lf]", inst->Solver.Grasp.Alpha);
                    inst->Solver.Grasp.Alpha = .1f;
                }
                
                if(p + 1 >= argc)
                    break;
                char *mistr = argv[p + 1];
                if(mistr[0] == '-')
                    continue;
                p += 1;
                sscanf(mistr, "%d", &inst->Solver.Grasp.MaxIterations);
                if(inst->Solver.Grasp.MaxIterations <= 0)
                {
                    TSP_LOG(LOG_WARN, "Invalid grasp max iteration value! [i=%d]", inst->Solver.Grasp.MaxIterations);
                    inst->Solver.Grasp.MaxIterations = 100;
                }
            }
            else if(!strcmp(mode, "genetic") || !strcmp(mode, "g"))
            {
                inst->Solver.Type = SOLVER_GENETIC;
                inst->Solver.Genetic.GroupCount  = 32;
                inst->Solver.Genetic.GroupSize   = 50;
                inst->Solver.Genetic.Generations = 100;
                
                for(int i = 0; i < 3; i++)
                {
                    if(p + 1 >= argc)
                        break;
                    char *opt = argv[p + 1];
                    if(opt[0] == '-')
                        break;
                    p += 1;
                    int param = 0;
                    sscanf(opt, "%d", &param);
                    inst->Solver.GeneticData[i] = param;
                }
            }
            else if(!strcmp(mode, "bender") || !strcmp(mode, "b"))
            {
                inst->Solver.Type = SOLVER_BENDER;
                inst->Solver.Bender.MaxRelaxationDepth = 2;
                inst->Solver.Bender.PatchMode = PATCH_EXACT;

                if(p + 1 >= argc)
                    break;
                char *param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p += 1;
                
                int depth = -1;
                sscanf(param, "%d", &depth);
                if(depth != -1)
                    inst->Solver.Bender.MaxRelaxationDepth = depth;
                else 
                    TSP_LOG(LOG_INFO, "Invalid Benders max relaxation depth [d=%s]", param);


                if(p + 1 >= argc)
                    break;
                param = argv[p + 1];
                if(param[0] == '-')
                    continue;
                p += 1;

                if (!strcmp(param, "quick") || !strcmp(param, "q"))
                    inst->Solver.Bender.PatchMode = PATCH_QUICK;
                else if (strcmp(param, "exact") && strcmp(param, "x"))
                    TSP_LOG(LOG_WARN, "Invalid Benders patch mode [mode=%s]", param);
                
            }
            else TSP_LOG(LOG_WARN, "Invalid solver mode [opt=%s]", mode);
        }
        else TSP_LOG(LOG_WARN, "Invalid option [opt=%s]", opt);
    }

    // Initialize the random map if no imput file is specified
    if(!inst->InputFile)
        Instance_CreateRandomCoords(inst, inst->NodeCount);
}

#include "utilities.h"
#include "debug.h"

#include <stdio.h>

static FILE *iTourPlotGNUPipe = NULL;
static FILE *iCostPlotGNUPipe = NULL;
void InitPlotSystem()
{

    const char *openCommand;
#if defined(_UNIX)
    openCommand = "gnuplot -persist 2>/dev/null";
#elif defined(_WIN)
    openCommand = "gnuplot -persist 2>NUL";
#else 
    openCommand = "gnuplot -persist";
#endif 

    iCostPlotGNUPipe = popen(openCommand, "w");
    iTourPlotGNUPipe = popen(openCommand, "w");

    TSP_ASSERT(DBG_ALWAYS, iCostPlotGNUPipe && iTourPlotGNUPipe, "Cannot open GNU plot pipes!");
}
void QuitPlotSystem()
{
    pclose(iTourPlotGNUPipe);
    pclose(iCostPlotGNUPipe);
}
void PlotTour(const Point *coords, const Solution *bestSol, const Solution *sol, int n)
{
    // Check that there are default solutions and coordinates to plot
    if (!bestSol || !coords || n == 0)
    {
        TSP_LOG(LOG_ERROR, "Missing best solution, or coordinates for plotting.\n");
        return;
    }  
    
    if(!bestSol->Seq) // uninitialized
        return;

    FILE *gnuplotPipe = iTourPlotGNUPipe;

    // Set the chart style to show both costs
    fprintf(gnuplotPipe, "set title 'TSP Tour - Current: %.2f | Best: %.2f'\n", sol ? sol->Cost : INFINITY, bestSol->Cost);
    
    fprintf(gnuplotPipe, "set pointsize 1\n"); // Point size
    
    // Re-enable the legend (key) so you can tell which line is which
    fprintf(gnuplotPipe, "set key outside top right\n"); 

    // Tell Gnuplot to expect TWO sets of inline data ('-')
    // We'll use blue for the current solution and green for the best solution
    fprintf(gnuplotPipe, "plot '-' title 'Best Tour' with linespoints pt 7 lw 3 %s",
                         (sol && sol->Seq) ? ", '-' title 'Current Tour' with lines\n" : "\n");

    for (int p = 0; p < n; p++)
    {
        int i = bestSol->Seq[p];
        fprintf(gnuplotPipe, "%lf %lf\n", coords[i].X, coords[i].Y);
    }
    // Close the cycle by returning to the first city
    int firstBest = bestSol->Seq[0];
    fprintf(gnuplotPipe, "%lf %lf\n", coords[firstBest].X, coords[firstBest].Y);
    
    // Tell Gnuplot that the SECOND dataset has ended
    fprintf(gnuplotPipe, "e\n");

    if(sol && sol->Seq) // optional
    {
        for (int p = 0; p < n; p++)
        {
            int i = sol->Seq[p];
            fprintf(gnuplotPipe, "%lf %lf\n", coords[i].X, coords[i].Y);
        }
        // Close the cycle by returning to the first city
        int firstSol = sol->Seq[0];
        fprintf(gnuplotPipe, "%lf %lf\n", coords[firstSol].X, coords[firstSol].Y);

        // Tell Gnuplot that the FIRST dataset has ended
        fprintf(gnuplotPipe, "e\n");
    }

    // Flush the pipe to execute
    fflush(gnuplotPipe);    
}

void PlotCosts(double bestCost, double currCost)
{
#define COST_PLOT_CACHE_SIZE 512
    static double iBestCostCache[COST_PLOT_CACHE_SIZE] = { };
    static double iCurrCostCache[COST_PLOT_CACHE_SIZE] = { };
    static int    iLast  = 0;
    static int    iFirst = 0;

    iBestCostCache[iLast] = bestCost;
    iCurrCostCache[iLast] = currCost;
    
    int next = (iLast + 1) % COST_PLOT_CACHE_SIZE;
    if(next == iFirst)
        iFirst = (iFirst + 1) % COST_PLOT_CACHE_SIZE;
    iLast = next;

    FILE *gnuplotPipe = iCostPlotGNUPipe;

    fprintf(gnuplotPipe, "set title 'Cost Plot'\n");
    
    fprintf(gnuplotPipe, "set key outside\n");   // Show the legend to distinguish arrays
    fprintf(gnuplotPipe, "set xlabel 'Iteration'\n");
    fprintf(gnuplotPipe, "set ylabel 'Cost'\n");
    fprintf(gnuplotPipe, "set pointsize 0.1\n");


    // Build the plot command for multiple arrays
    fprintf(gnuplotPipe, "plot ");
    fprintf(gnuplotPipe, "'-' title 'Best Cost' with linespoints pt 7");
    fprintf(gnuplotPipe, ", ");
    fprintf(gnuplotPipe, "'-' title 'Current Cost' with linespoints pt 7");
    fprintf(gnuplotPipe, "\n");

    // Feed data for each array sequentially
    int p = iFirst;
    int i = 0;
    do {
        fprintf(gnuplotPipe, "%d %lf\n", i, iBestCostCache[p]);
        i++;
        p = (p + 1) % COST_PLOT_CACHE_SIZE;
    } while(p != iLast);
    if(i == 1) // single point 
        fprintf(gnuplotPipe, "%d %lf\n", 1, iBestCostCache[iFirst] + 1); // readd the same point to plot a line 
                                                                                         // the offset is added to remove a gnu warning 

    fprintf(gnuplotPipe, "e\n");
    
    p = iFirst;
    i = 0;
    do {
        fprintf(gnuplotPipe, "%d %lf\n", i, iCurrCostCache[p]);
        i++;
        p = (p + 1) % COST_PLOT_CACHE_SIZE;
    } while(p != iLast);
    if(i == 1) // single point 
        fprintf(gnuplotPipe, "%d %lf\n", 1, iCurrCostCache[iFirst] + 1); // readd the same point to plot a line 
                                                                                         // the offset is added to remove a gnu warning

    fprintf(gnuplotPipe, "e\n");

    fflush(gnuplotPipe);    
}

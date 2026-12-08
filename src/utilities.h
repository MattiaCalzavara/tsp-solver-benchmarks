#pragma once 

#include <math.h>
#include <stddef.h>
#include <stdio.h>
#include <stdint.h>
#include <stdbool.h>
#include <stdlib.h>
#include <limits.h>
#include <string.h>
#include <time.h>
#include <stdbool.h>

#include "tsp.h"

#define EPSILON 1e-9
#define TSP_MIN(a, b) ((a) < (b) ? (a) : (b))
#define TSP_MAX(a, b) ((a) > (b) ? (a) : (b))
#define TSP_CLAMP(x, bottom, top) ((x) > (top) ? (top) : ((x) < (bottom) ? (bottom) : (x)))

#define SOLUTION_INIT (Solution) { NULL, INFINITY }
#define SOLUTION_INITN(n) (Solution) { (int*) malloc(sizeof(int) * (n)), INFINITY }
/** Creates a new solution structure with a permutation buffer of n elements. */
static inline void Solution_Destroy(Solution *sol) { free(sol->Seq); }
static inline void Solution_Copy(Solution *dst, const Solution *src, int n)
{
    memcpy(dst->Seq, src->Seq, n * sizeof(int));
    dst->Cost = src->Cost;
}
static inline void Solution_Clear(Solution *sol) 
{
    Solution_Destroy(sol);
    *sol = SOLUTION_INIT;
}

#define OPT_PARSE_OK 0
#define OPT_PARSE_NOT_FOUND 1
#define OPT_PARSE_FORMAT_ERROR 2

/** Parses a TSP OPT and retrieves the optimal solution. */
int ParseOPTFile(Solution *optSol, const Instance *inst);


/* ---------------------------------- GENERIC ----------------------------------- */


static inline bool Equal(double a, double b) { return b - EPSILON <= a && a <= b + EPSILON; }
static inline bool GreaterThan(double a, double b) { return a > b + EPSILON; }
static inline bool LowerThan(double a, double b) { return a < b - EPSILON; }
static inline bool LowerThanOrEqual(double a, double b) { return a <= b + EPSILON; }

static inline double Cost(const Instance *inst, int i, int j) { return inst->DistanceMatrix[i * inst->NodeCount + j]; }
static inline double Dist(Point v, Point w) 
{
    double dx = v.X - w.X;
    double dy = v.Y - w.Y;
    return sqrt(dx * dx + dy * dy);
}
static inline double IntDist(Point v, Point w) 
{
    double dx = v.X - w.X;
    double dy = v.Y - w.Y;
    return floor(sqrt(dx * dx + dy * dy) + 0.5);
}
static inline bool TimeLimitExceeded(const Instance *inst) { return time(NULL) - inst->StartTime >= inst->TimeLimit; }



/* -------------------------- PLOTTING ------------------------------ */ 


void InitPlotSystem();
void QuitPlotSystem();
/**
 * @brief Plots the tour of the current solution in the top layer.
 */
void PlotTour(const Point *coords, const Solution *bestSol, const Solution *sol, int n);

/**
 * @brief Plots the cost history updated with the current and best cost.
 */ 
void PlotCosts(double bestCost, double currCost);



/* ----------------------- BITSET ------------------------ */ 



typedef uintptr_t BitsetChunk;  
typedef BitsetChunk *Bitset;

#define BITS_PER_CHUNK (8 * sizeof(uintptr_t))                                 // Compatible with 32 and 64 bit archs.
#define BITS_TO_CHUNKS(bits) ((bits + BITS_PER_CHUNK - 1) / BITS_PER_CHUNK) // Ceiling division with the number of bits in a chunk.
#define CHUNK(i) (i / BITS_PER_CHUNK)
#define BIT(i)   (i % BITS_PER_CHUNK)

static inline Bitset Bitset_Create(size_t capacity) 
{ 
    Bitset bitset = (Bitset)calloc(BITS_TO_CHUNKS(capacity), sizeof(BitsetChunk)); 
    if(!bitset)
    {
        perror("Not enough memory");
        exit(1);
    }
    return bitset;
}
static inline void   Bitset_Destroy(Bitset bitset) { free(bitset); }
static inline void   Bitset_Set(Bitset bitset, size_t i) {        bitset[CHUNK(i)] |= (BitsetChunk)1 << BIT(i); }
static inline bool   Bitset_Get(Bitset bitset, size_t i) { return bitset[CHUNK(i)] &  (BitsetChunk)1 << BIT(i); }
static inline void   Bitset_ClearAll(Bitset bitset, int n) { memset(bitset, 0, BITS_TO_CHUNKS(n) * sizeof(BitsetChunk)); }

/* ----------------------- THREADS -------------------------- */ 

#define TSP_MAX_THREADS 128

/** 
 * Sets the argument pointer for a spacific thread. 
 * @param thread The thread id.
 * @param args The argument pointer.
 */
void ThreadPool_SetArgs(int thread, void *args);
/** Sets the current pool callback. */
void ThreadPool_SetCallback(void(callback)(void*));

/**
 * Initiate a pool of threads. Those threads will be idle until ThreadPool_Run is called.
 * @param threads The number of threads to instantiate.
 * @param callback The function to call at each ThreadPool_Run call.
 */
void ThreadPool_Create(int threads, void(callback)(void*));
/**
 * Resizes the thread pool, by destroying exess threads or creating new ones.
 * @param threads The new number of threads.
 * @param callback The function to call at each ThreadPool_Run call.
 */
void ThreadPool_Resize(int threads, void(callback)(void*));
/** Destroys the thread pool, closing all threads. */ 
void ThreadPool_Destroy();
/** Runs all the instantiated threads with the setted callback. */
void ThreadPool_Run();

void SetOSInterrupt(Instance *inst);
void RestoreOSInterrupt();
int GetMaxThreads();

static inline int Instance_MaxThreads(const Instance *inst)
{
    int threadCount = TSP_MIN(inst->MaxThreads, GetMaxThreads());
    if(threadCount <= 0)
        threadCount = GetMaxThreads();
    return threadCount;
}

/* ------------------------- RAND ------------------------ */ 

#define TSP_RAND_MAX INT_MAX
/**
 * Generates a random positive integer between 0 and INT_MAX.
 * @param rand The random number generator.
 */ 
static inline int Rand(unsigned int *rand) 
{
    unsigned int x = *rand;
    x ^= x << 13;
    x ^= x >> 17;
    x ^= x << 5;
    *rand = x;
    return (int)(x & 0x7fffffff);
}
/** 
 * Correctly initializes a random number generator.
 * @param seed The seed of the generator, if zero the seed is set to the current time.
 */
static inline unsigned int SetRand(unsigned int seed) { return seed ? seed : (unsigned int)time(NULL); }


/* ----------------------- TOURS ----------------------------- */


/**
 * Converts a successor sequence to a permutation sequence.
 * @param seq The output permutation sequence.
 * @param succ The input successor sequence.
 * @param n The number of nodes.
 */
void Succ2Seq(int *seq, const int *succ, int n);

/**
 * Creates a successor list, which is useful for quickly identifying subtours and their components, as well as for patching solutions in the candidate callback.
 * @param succ The array to store the successors.
 * @param x The fractional solution.
 * @param n The number of nodes.
 */
void X2Succ(int *succ, const double *x, int n);

/**
 * Creates a sequence of nodes, which is useful for evaluating the cost of the solution and for updating the incumbent solution when a better one is found.
 * @param seq The array to store the sequence.
 * @param x The fractional solution.
 * @param n The number of nodes.
 */
void X2Seq(int *seq, double *x, int n);

/**
 * Converts a permutation sequence into a representation where ind contains the indices of the non-zero variables and val contains the values (1.0).
 * @param ind The output indices array.
 * @param val The output value array.
 * @param seq The input permutation sequence.
 * @param n The number of nodes.
 */
void Seq2IndVal(int *ind, double *val, const int *seq, int n);

/**
 * Converts a permutation sequence into a triangular matrix representation where x_ij=1 means that edge ij exists and 0.0 means that it does not exists.
 * @param x The output matrix.
 * @param seq The input permutation sequence.
 * @param n The number of nodes.
 */
void Seq2X(double *x, const int *seq, int n);

double TourCost(int *seq, const Instance *inst);
double PartialTourCost(const int *seq, const Instance *inst, int n);

static inline int Edges(int n) { return n * (n - 1) / 2; }
/**
 * Calculates the position of an edge in a flat array representation of an upper triangular matrix.
 * @param i: The first node index.
 * @param j: The second node index.
 * @param n: The number of nodes.
 * @return: The position of the edge in the flat array.
 */
static inline int XPos(int i, int j, int n) 
{
    if (i > j) 
    { 
        int tmp = i; 
        i = j; 
        j = tmp; 
    }
    // Formula for flat index of upper triangular matrix (excluding diagonal)
    return i * n - i * (i + 1) / 2 + j - i - 1;
}


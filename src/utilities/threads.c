#include "debug.h"
#include "utilities.h"

#include "pthread.h"

// --- Thread Pool Synchronization State ---
typedef void(*iCallback)(void*);
static pthread_t iPoolThreads[TSP_MAX_THREADS];
static void     *iPoolArgs[TSP_MAX_THREADS];
static iCallback iPoolCallback;
static int       iPoolThreadIds[TSP_MAX_THREADS]; // To pass the index cleanly
static int       iActiveThreadCount = 0;

static pthread_mutex_t iPoolMutex = PTHREAD_MUTEX_INITIALIZER;
static pthread_cond_t  iCondStart  = PTHREAD_COND_INITIALIZER;
static pthread_cond_t  iCondDone   = PTHREAD_COND_INITIALIZER;

static bool iKeepAlive = true;   // Set to false to kill threads on exit
static int iPoolRun = 0;         // Syncronizes the thread runs
static int iThreadsWorking = 0;  // Countdown until Run is complete

static void *iThreadRuntime(void *arg)
{
    int thread_idx = *(int*)arg;
    int run = 0;
    while (1) 
    {
        // Wait for work to be assigned
        pthread_mutex_lock(&iPoolMutex);
        while (iPoolRun == run && iKeepAlive) 
            pthread_cond_wait(&iCondStart, &iPoolMutex); 

        // If the pool is shutting down, break the loop and exit
        if (!iKeepAlive) 
        {
            pthread_mutex_unlock(&iPoolMutex);
            break;
        }
        
        run = iPoolRun;
        pthread_mutex_unlock(&iPoolMutex);

        // Run the callback
        iPoolCallback(iPoolArgs[thread_idx]);

        pthread_mutex_lock(&iPoolMutex);
        iThreadsWorking--;
        if (iThreadsWorking == 0)
            pthread_cond_signal(&iCondDone); 
        
        pthread_mutex_unlock(&iPoolMutex);
    }

    return NULL;
}
void ThreadPool_SetArgs(int thread, void *args)
{
    TSP_ASSERT(DBG_LOW, thread < TSP_MAX_THREADS, "Too many threads used!");
    iPoolArgs[thread] = args;
}
void ThreadPool_SetCallback(iCallback callback)
{
    iPoolCallback = callback;
}
void ThreadPool_Create(int threads, iCallback callback) 
{
    TSP_ASSERT(DBG_LOW, threads < TSP_MAX_THREADS, "Too many threads used!");
    iActiveThreadCount = threads;
    iKeepAlive = true;
    iPoolRun = 0;
    iThreadsWorking = 0;
    iPoolCallback = callback;

    for (int t = 0; t < threads; t++) {
        iPoolThreadIds[t] = t;
        pthread_create(&iPoolThreads[t], NULL, iThreadRuntime, &iPoolThreadIds[t]);
    }
}
void ThreadPool_Resize(int threads, void(callback)(void*))
{
    if(threads == iActiveThreadCount)
        return;
    ThreadPool_Destroy();
    ThreadPool_Create(threads, callback);
}

void ThreadPool_Destroy() 
{
    pthread_mutex_lock(&iPoolMutex);

    iKeepAlive = false;
    iPoolRun++;
    pthread_cond_broadcast(&iCondStart);
    pthread_mutex_unlock(&iPoolMutex);

    // Wait for threads to cleanly exit
    for (int t = 0; t < iActiveThreadCount; t++)
        pthread_join(iPoolThreads[t], NULL);
}

void ThreadPool_Run() {
    pthread_mutex_lock(&iPoolMutex);
    
    // Set up the barrier
    iThreadsWorking = iActiveThreadCount;
    
    // Wake up ALL sleeping workers simultaneously 
    iPoolRun++;
    pthread_cond_broadcast(&iCondStart); 

    // Main thread goes to sleep until all workers report finished
    while (iThreadsWorking > 0)
        pthread_cond_wait(&iCondDone, &iPoolMutex);
    
    // Reset the barrier for the next run
    pthread_mutex_unlock(&iPoolMutex);
}

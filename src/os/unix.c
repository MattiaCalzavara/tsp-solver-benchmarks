#include "debug.h"
#ifdef _UNIX 

#include "utilities.h"
#include <unistd.h>
#include <signal.h>

int GetMaxThreads()
{
    return sysconf(_SC_NPROCESSORS_ONLN);
}

// Global or static pointer to hold the instance context
static Instance *iInstance = NULL;

// The actual signal handler called by the OS
static void iInterruptCallback(int signum) 
{
    TSP_ASSERT(DBG_LOW, signum == SIGINT, "This function should be only called on SIGINT [signum=%d]", signum);

    if(iInstance) // Force any function to exit due to time-limit
        iInstance->TimeLimit = 0;
}

// Your requested function
void SetOSInterrupt(Instance *inst) {
    // Save the instance context for the handler to use
    iInstance = inst;

    // Set up the sigaction struct
    struct sigaction sa;
    sa.sa_handler = iInterruptCallback;
    sigemptyset(&sa.sa_mask);
    sa.sa_flags = SA_RESTART; // We don't want system calls to be interrupted

    // Register the handler for SIGINT (Ctrl-C)
    sigaction(SIGINT, &sa, NULL);
    
    TSP_LOG(LOG_INFO, "Ctrl-C handler setted");
}
void RestoreOSInterrupt() 
{
    struct sigaction sa;
    
    // SIG_DFL tells the OS to reset to the default action (termination)
    sa.sa_handler = SIG_DFL; 
    sigemptyset(&sa.sa_mask);
    sa.sa_flags = 0;
    
    sigaction(SIGINT, &sa, NULL);
    
    // Optional: Clean up the global pointer since it's no longer needed
    iInstance = NULL; 
    TSP_LOG(LOG_INFO, "Ctrl-C handler restored to default");
}
#endif //_UNIX

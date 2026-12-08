#pragma once 

#include "tsp.h"
#include "utilities.h"

#include <stdio.h>
#include <assert.h>

#define LOG_PLOT 4
#define LOG_INFO 3
#define LOG_WARN 2 
#define LOG_ERROR 1

#define NO_DEBUG 0
#define DBG_ALWAYS 0
#define DBG_LOW 1 
#define DBG_MID 2 
#define DBG_HIGH 3

#ifndef DEBUG_LEVEL 
#define DEBUG_LEVEL NO_DEBUG
#endif 

#ifndef LOG_LEVEL 
#define LOG_LEVEL LOG_WARN
#endif 



bool AssertTour(Solution sol, const Instance *inst);
bool AssertTour_Succ(int *succ, double cost, const Instance *inst);

#define TSP_LOG(mode, ...) do { \
    if(mode <= LOG_LEVEL)\
    {\
        if     (mode == LOG_INFO ) printf("\033[0;32m[INFO] ");    /* color green  */ \
        else if(mode == LOG_WARN ) printf("\033[0;33m[WARNING] "); /* color yellow */ \
        else if(mode == LOG_ERROR) printf("\033[0;31m[ERROR] ");   /* color red    */ \
        printf(__VA_ARGS__);\
        printf("\033[0m\n"); /* reset colors */ \
    }\
} while(0)

#define TSP_ASSERT(mode, x, ...) if(mode <= DEBUG_LEVEL && !(x)) do { \
    TSP_LOG(LOG_ERROR, __VA_ARGS__);     \
    printf("\033[0;31mAt %s:%d \033[0m\n", __FILE__, __LINE__);   \
    if(mode == DBG_ALWAYS) exit(1);           \
    else abort();                             \
} while(0)

#if LOG_LEVEL == LOG_PLOT 
#define TSP_IFPLOTTING(code) code
#else
#define TSP_IFPLOTTING(code)
#endif

void PrintInstance(const Instance *inst);

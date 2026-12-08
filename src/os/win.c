#ifdef _WIN


#include "utilities.h"
#include <windows.h>

int GetMaxThreads() 
{
    SYSTEM_INFO sysinfo;
    GetSystemInfo(&sysinfo);
    return sysinfo.dwNumberOfProcessors;
}

#endif /* ifdef _WIN */ 



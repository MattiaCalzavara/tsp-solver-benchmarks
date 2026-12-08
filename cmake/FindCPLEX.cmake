find_path(CPLEX_INCLUDE_DIR NAMES ilcplex/cplex.h
    HINTS "${CPLEX_ROOT_DIR}/cplex/include")
find_library(CPLEX_LIBRARY NAMES cplex cplex2211
    HINTS "${CPLEX_ROOT_DIR}/cplex/lib"
    PATH_SUFFIXES x86-64_linux/static_pic arm64_osx/static_pic x86-64_osx/static_pic)
include(FindPackageHandleStandardArgs)
find_package_handle_standard_args(CPLEX REQUIRED_VARS CPLEX_LIBRARY CPLEX_INCLUDE_DIR)
set(CPLEX_INCLUDE_DIRS "${CPLEX_INCLUDE_DIR}")
set(CPLEX_LIBRARIES "${CPLEX_LIBRARY}")
mark_as_advanced(CPLEX_INCLUDE_DIR CPLEX_LIBRARY)

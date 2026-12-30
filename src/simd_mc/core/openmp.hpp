#pragma once

#ifndef _OPENMP
#error "simd_mc pricing requires OpenMP. Compile and link with -fopenmp."
#endif
#include <omp.h>

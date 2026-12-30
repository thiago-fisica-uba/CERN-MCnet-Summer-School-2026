#pragma once
// The same source is compiled by the host compiler and by nvcc.

#ifdef __CUDACC__
#define HOST_DEVICE __host__ __device__
#else
#define HOST_DEVICE
#endif

HOST_DEVICE inline void atomic_add(double* target, double value) {
#ifdef __CUDA_ARCH__
  atomicAdd(target, value);
#else
#pragma omp atomic
  *target += value;
#endif
}

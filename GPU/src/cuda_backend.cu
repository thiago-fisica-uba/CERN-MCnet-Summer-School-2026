// The device code on a GPU.

#include <cuda_runtime.h>
#include <curand.h>

#include <stdexcept>
#include <string>

#include "device_backend.h"

namespace {

void check(cudaError_t status) {
  if (status != cudaSuccess) throw std::runtime_error(std::string("CUDA: ") + cudaGetErrorString(status));
}

void check(curandStatus_t status) {
  if (status != CURAND_STATUS_SUCCESS) throw std::runtime_error("curand: status " + std::to_string(status));
}

constexpr unsigned kThreadsPerBlock = 256;

// One thread per event. The last block can have idle threads, so any batch size is allowed.
template <class F>
__global__ void event_kernel(std::size_t n, F f) {
  const std::size_t event = threadIdx.x + static_cast<std::size_t>(blockDim.x) * blockIdx.x;
  if (event < n) f(event);
}

class CudaExecutor {
 public:
  explicit CudaExecutor(unsigned seed) {
    int devices = 0;
    check(cudaGetDeviceCount(&devices));
    if (devices == 0) throw std::runtime_error("CUDA: no device found");
    check(curandCreateGenerator(&generator_, CURAND_RNG_PSEUDO_PHILOX4_32_10));
    check(curandSetPseudoRandomGeneratorSeed(generator_, seed));
  }
  ~CudaExecutor() { curandDestroyGenerator(generator_); }
  CudaExecutor(const CudaExecutor&) = delete;
  CudaExecutor& operator=(const CudaExecutor&) = delete;

  // Returns before the kernel has finished.
  template <class F>
  void for_each(std::size_t n, const F& f) {
    const unsigned blocks = static_cast<unsigned>((n + kThreadsPerBlock - 1) / kThreadsPerBlock);
    event_kernel<<<blocks, kThreadsPerBlock>>>(n, f);
    check(cudaGetLastError());
  }
  void synchronize() { check(cudaDeviceSynchronize()); }
  void uniform(double* r, std::size_t n) { check(curandGenerateUniformDouble(generator_, r, n)); }

 private:
  curandGenerator_t generator_{};
};

}  // namespace

Result run_cuda(const Config& c) {
  CudaExecutor device(c.seed);
  return run_on_device(c, device);
}

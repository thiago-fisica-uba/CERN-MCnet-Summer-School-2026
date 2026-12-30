// The device code on CPU threads, with THRUST_DEVICE_SYSTEM = OMP.

#include <omp.h>
#include <thrust/for_each.h>

#include <stdexcept>

#include "device_backend.h"

namespace {

struct OpenMPExecutor {
  template <class F>
  void for_each(std::size_t n, const F& f) {
    thrust::for_each_n(thrust::device, thrust::counting_iterator<std::size_t>(0), n, f);
  }
  void synchronize() {}
  void uniform(double*, std::size_t) { throw std::invalid_argument("curand needs the cuda backend"); }
};

}  // namespace

Result run_thrust(const Config& c) {
  omp_set_num_threads(c.threads);
  OpenMPExecutor device;
  return run_on_device(c, device);
}

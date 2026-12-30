#pragma once
// Options of a run, its results, and the backends.

#include <cmath>
#include <cstddef>
#include <cstdint>
#include <string>
#include <vector>

#include "histogram.h"
#include "indexing.h"
#include "rambo.h"
#include "timing.h"

struct Config {
  std::string backend = "serial";   // serial, openmp, thrust (program rambo_thrust), cuda
  std::string layout = "soa";       // aos, soa
  std::string offload = "all";      // all, momenta (thrust and cuda: what runs on the device)
  std::string rng = "philox";       // philox, curand (cuda with offload = all)
  std::string histogram = "sort";   // sort, atomic (thrust and cuda)
  bool synchronize = true;          // cuda: wait for the device before reading a timer
  bool first_particle_only = false; // histograms with statistically independent entries
  int threads = 1;
  std::uint32_t seed = 1;
  std::size_t batch_size = 10240, n_batches = 100;
  rambo::Kinematics kin{2, 1000.0, 1.0, 1.0};
  std::string output, timing, dump;

  int histogram_particles() const { return first_particle_only ? 1 : kin.n_particles; }
  Axis y_axis() const { return {-5, 5, 50}; }
  Axis pt_axis() const { return {0, 0.5 * std::sqrt(kin.x1 * kin.x2) * kin.e_cms, 50}; }
};

struct Result {
  Histogram y, pt;
  std::vector<Task> tasks;
  double wall = 0;

  explicit Result(const Config& c) : y(c.y_axis()), pt(c.pt_axis()) {}
};

Result run_cpu(const Config&);     // serial and openmp
Result run_thrust(const Config&);  // Thrust algorithms on OpenMP threads
Result run_cuda(const Config&);

// Call f with the indexer selected at run time.
template <class F>
auto with_layout(const Config& c, F&& f) {
  if (c.layout == "aos") return f(ArrayOfStructs{c.batch_size, c.kin.n_particles});
  return f(StructOfArrays{c.batch_size, c.kin.n_particles});
}

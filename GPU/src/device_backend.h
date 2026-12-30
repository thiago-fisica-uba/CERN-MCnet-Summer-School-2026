#pragma once
// Event loop with the data on a device, written with Thrust. The executor starts the kernels:
//   for_each(n, f)     call f(event) for event = 0 ... n-1 on the device
//   synchronize()      wait until the device has finished
//   uniform(r, n)      fill r with n random numbers from the library of the device
// With CUDA the device is a GPU. With the OpenMP system of Thrust it is the CPU, and the same code can be tested there.

#include <thrust/copy.h>
#include <thrust/device_vector.h>
#include <thrust/execution_policy.h>
#include <thrust/iterator/counting_iterator.h>
#include <thrust/iterator/transform_iterator.h>
#include <thrust/reduce.h>
#include <thrust/sort.h>
#include <thrust/transform.h>

#include <vector>

#include "cpu_loops.h"
#include "run.h"

template <class T>
T* raw(thrust::device_vector<T>& v) {
  return thrust::raw_pointer_cast(v.data());
}

struct Square {
  HOST_DEVICE double operator()(double x) const { return x * x; }
};

// Entry k of a histogram is particle k % particles of event k / particles.
template <class Indexer>
struct EntryToBin {
  ParticleBins<Indexer> bins;
  int particles;
  bool rapidity;
  HOST_DEVICE int operator()(std::size_t k) const {
    const int i = static_cast<int>(k % particles);
    return rapidity ? bins.y(k / particles, i) : bins.pt(k / particles, i);
  }
};

struct EntryToWeight {
  const double* w;
  int particles;
  HOST_DEVICE double operator()(std::size_t k) const { return w[k / particles]; }
};

// Histogram without shared bins: sort the entries by bin and add up the runs of equal bins.
class SortedHistogram {
 public:
  explicit SortedHistogram(std::size_t entries, int n_bins)
      : bins_(entries), weights_(entries), used_(n_bins + 1), sums_(n_bins + 1) {}

  template <class Indexer>
  void fill(const EntryToBin<Indexer>& to_bin, const EntryToWeight& to_weight, Histogram& histogram) {
    const thrust::counting_iterator<std::size_t> first(0);
    thrust::transform(thrust::device, first, first + bins_.size(), bins_.begin(), to_bin);
    thrust::transform(thrust::device, first, first + bins_.size(), weights_.begin(), to_weight);
    thrust::sort_by_key(bins_.begin(), bins_.end(), weights_.begin());
    const std::vector<double> sumw = reduce(weights_.begin());
    const std::vector<double> sumw2 = reduce(thrust::make_transform_iterator(weights_.begin(), Square{}));
    std::vector<int> used(sumw.size());
    thrust::copy(used_.begin(), used_.begin() + used.size(), used.begin());
    for (std::size_t j = 0; j < used.size(); ++j) histogram.add(used[j], sumw[j], sumw2[j]);
  }

 private:
  template <class Iterator>
  std::vector<double> reduce(Iterator values) {
    const auto end = thrust::reduce_by_key(bins_.begin(), bins_.end(), values, used_.begin(), sums_.begin());
    std::vector<double> sums(end.second - sums_.begin());
    thrust::copy(sums_.begin(), end.second, sums.begin());
    return sums;
  }

  thrust::device_vector<int> bins_;
  thrust::device_vector<double> weights_;
  thrust::device_vector<int> used_;
  thrust::device_vector<double> sums_;
};

// Histogram with shared bins and atomic additions.
template <class Indexer>
struct FillAtomic {
  ParticleBins<Indexer> bins;
  const double* w;
  int particles;
  double *y_sumw, *y_sumw2, *pt_sumw, *pt_sumw2;
  HOST_DEVICE void operator()(std::size_t event) const {
    const double weight = w[event];
    for (int i = 0; i < particles; ++i) {
      const int y = bins.y(event, i), pt = bins.pt(event, i);
      atomic_add(y_sumw + y, weight);
      atomic_add(y_sumw2 + y, weight * weight);
      atomic_add(pt_sumw + pt, weight);
      atomic_add(pt_sumw2 + pt, weight * weight);
    }
  }
};

// Everything runs on the device. Only the contents of the histograms are copied to the host.
template <class Executor, class Indexer>
Result run_all_on_device(const Config& c, const Indexer& at, Executor& device) {
  Result result(c);
  const std::size_t n = c.batch_size, size = 4 * n * c.kin.n_particles;
  const int particles = c.histogram_particles(), bins = c.y_axis().n_bins + 1;
  thrust::device_vector<double> r(size), p(size), w(n);
  thrust::device_vector<double> y_sumw(bins), y_sumw2(bins), pt_sumw(bins), pt_sumw2(bins);
  const bool atomic = c.histogram == "atomic";
  SortedHistogram sorted(atomic ? 0 : n * particles, c.y_axis().n_bins);
  const ParticleBins<Indexer> to_bins{raw(p), at, result.y.axis, result.pt.axis};
  Task t_random{"random numbers"}, t_momenta{"momenta"}, t_weights{"weights"}, t_histograms{"histograms"};

  Timer wall, timer;
  const auto stop = [&](Task& task) {
    if (c.synchronize) device.synchronize();
    task.add(timer.elapsed());
    timer.reset();
  };
  for (std::size_t batch = 0; batch < c.n_batches; ++batch) {
    timer.reset();
    if (c.rng == "curand")
      device.uniform(raw(r), size);
    else
      device.for_each(n, FillRandom<Indexer>{raw(r), at, batch * n, c.seed});
    stop(t_random);
    device.for_each(n, FillMomenta<Indexer>{raw(p), raw(r), at, c.kin});
    stop(t_momenta);
    device.for_each(n, FillWeights<Indexer>{raw(w), raw(p), at});
    stop(t_weights);
    if (atomic) {
      device.for_each(n, FillAtomic<Indexer>{to_bins, raw(w), particles, raw(y_sumw), raw(y_sumw2), raw(pt_sumw),
                                             raw(pt_sumw2)});
    } else {
      sorted.fill(EntryToBin<Indexer>{to_bins, particles, true}, EntryToWeight{raw(w), particles}, result.y);
      sorted.fill(EntryToBin<Indexer>{to_bins, particles, false}, EntryToWeight{raw(w), particles}, result.pt);
    }
    stop(t_histograms);
  }
  if (atomic) {
    thrust::copy(y_sumw.begin(), y_sumw.end(), result.y.sumw.begin());
    thrust::copy(y_sumw2.begin(), y_sumw2.end(), result.y.sumw2.begin());
    thrust::copy(pt_sumw.begin(), pt_sumw.end(), result.pt.sumw.begin());
    thrust::copy(pt_sumw2.begin(), pt_sumw2.end(), result.pt.sumw2.begin());
  }
  device.synchronize();
  result.wall = wall.elapsed();
  result.tasks = {t_random, t_momenta, t_weights, t_histograms};
  return result;
}

// Only the momenta are computed on the device. The rest stays on the host and the data are copied in both directions.
template <class Executor, class Indexer>
Result run_momenta_on_device(const Config& c, const Indexer& at, Executor& device) {
  Result result(c);
  const std::size_t n = c.batch_size, size = 4 * n * c.kin.n_particles;
  std::vector<double> r(size), p(size), w(n);
  thrust::device_vector<double> d_r(size), d_p(size);
  Task t_random{"random numbers"}, t_to_device{"copy to device"},
      t_momenta{"momenta"}, t_to_host{"copy to host"}, t_weights{"weights"}, t_histograms{"histograms"};

  Timer wall, timer;
  const auto stop = [&](Task& task) {
    if (c.synchronize) device.synchronize();
    task.add(timer.elapsed());
    timer.reset();
  };
  for (std::size_t batch = 0; batch < c.n_batches; ++batch) {
    timer.reset();
    loop(n, 1, FillRandom<Indexer>{r.data(), at, batch * n, c.seed});
    stop(t_random);
    thrust::copy(r.begin(), r.end(), d_r.begin());
    stop(t_to_device);
    device.for_each(n, FillMomenta<Indexer>{raw(d_p), raw(d_r), at, c.kin});
    stop(t_momenta);
    thrust::copy(d_p.begin(), d_p.end(), p.begin());
    stop(t_to_host);
    loop(n, 1, FillWeights<Indexer>{w.data(), p.data(), at});
    stop(t_weights);
    fill_histograms(ParticleBins<Indexer>{p.data(), at, result.y.axis, result.pt.axis}, w, c.histogram_particles(), 1,
                    result.y, result.pt);
    stop(t_histograms);
  }
  result.wall = wall.elapsed();
  result.tasks = {t_random, t_to_device, t_momenta, t_to_host, t_weights, t_histograms};
  return result;
}

template <class Executor>
Result run_on_device(const Config& c, Executor& device) {
  return with_layout(c, [&](const auto& at) {
    return c.offload == "momenta" ? run_momenta_on_device(c, at, device) : run_all_on_device(c, at, device);
  });
}

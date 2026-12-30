#pragma once
// Loops over the events of a batch on the host.

#include <cstddef>
#include <vector>

#include "histogram.h"
#include "kernels.h"

template <class F>
void loop(std::size_t n, int threads, const F& f) {
  if (threads == 1) {
    for (std::size_t event = 0; event < n; ++event) f(event);
    return;
  }
#pragma omp parallel for num_threads(threads) schedule(static)
  for (std::size_t event = 0; event < n; ++event) f(event);
}

// Several threads can hit the same bin, so each one fills its own copy and the copies are added at the end.
template <class Indexer>
void fill_histograms(const ParticleBins<Indexer>& bins, const std::vector<double>& w, int particles, int threads,
                     Histogram& y, Histogram& pt) {
#pragma omp parallel num_threads(threads) if (threads > 1)
  {
    Histogram my_y(y.axis), my_pt(pt.axis);
#pragma omp for schedule(static)
    for (std::size_t event = 0; event < w.size(); ++event)
      for (int i = 0; i < particles; ++i) {
        my_y.add(bins.y(event, i), w[event], w[event] * w[event]);
        my_pt.add(bins.pt(event, i), w[event], w[event] * w[event]);
      }
#pragma omp critical
    {
      for (int b = 0; b <= y.axis.n_bins; ++b) y.add(b, my_y.sumw[b], my_y.sumw2[b]);
      for (int b = 0; b <= pt.axis.n_bins; ++b) pt.add(b, my_pt.sumw[b], my_pt.sumw2[b]);
    }
  }
}

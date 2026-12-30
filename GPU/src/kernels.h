#pragma once
// Work done for one event. Each functor is called with an event index by a loop on the CPU, by OpenMP threads,
// by Thrust, or by the threads of a CUDA kernel.

#include <cstddef>
#include <cstdint>

#include "histogram.h"
#include "philox.h"
#include "rambo.h"

template <class Indexer>
struct FillRandom {
  double* r;
  Indexer at;
  std::uint64_t first_event;
  std::uint32_t seed;

  HOST_DEVICE void operator()(std::size_t event) const {
    const std::uint64_t id = first_event + event;
    for (int i = 0; i < 2 * at.n_particles; ++i) {
      const Philox block(static_cast<std::uint32_t>(i), 0, static_cast<std::uint32_t>(id),
                         static_cast<std::uint32_t>(id >> 32), seed, 0);
      for (int j = 0; j < 2; ++j) r[at(event, i / 2, 2 * (i % 2) + j)] = block.uniform(j);
    }
  }
};

template <class Indexer>
struct FillMomenta {
  double* p;
  const double* r;
  Indexer at;
  rambo::Kinematics kin;

  HOST_DEVICE void operator()(std::size_t event) const { rambo::fill_event(p, r, at, event, kin); }
};

template <class Indexer>
struct FillWeights {
  double* w;
  const double* p;
  Indexer at;

  HOST_DEVICE void operator()(std::size_t event) const { w[event] = rambo::event_weight(p, at, event, at.n_particles); }
};

// Bins of the rapidity and of the transverse momentum of a particle.
template <class Indexer>
struct ParticleBins {
  const double* p;
  Indexer at;
  Axis y_axis, pt_axis;

  HOST_DEVICE int y(std::size_t event, int i) const {
    return y_axis.bin(rambo::rapidity(p[at(event, i, 0)], p[at(event, i, 1)], p[at(event, i, 2)], p[at(event, i, 3)]));
  }
  HOST_DEVICE int pt(std::size_t event, int i) const {
    return pt_axis.bin(rambo::transverse_momentum(p[at(event, i, 1)], p[at(event, i, 2)]));
  }
};

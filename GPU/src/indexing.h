#pragma once
// Position of a number (event, particle, component) in the storage of a batch.
// The component runs over (E, px, py, pz) for momenta and over the four random numbers of a particle.

#include <cstddef>

#include "portability.h"

// Array of structs: event -> particle -> component. All the data of one event are contiguous.
struct ArrayOfStructs {
  std::size_t n_events;
  int n_particles;
  HOST_DEVICE std::size_t operator()(std::size_t event, int particle, int component) const {
    return 4 * (n_particles * event + particle) + component;
  }
};

// Struct of arrays: component -> particle -> event. The same number of consecutive events is contiguous.
struct StructOfArrays {
  std::size_t n_events;
  int n_particles;
  HOST_DEVICE std::size_t operator()(std::size_t event, int particle, int component) const {
    return n_events * (n_particles * component + particle) + event;
  }
};

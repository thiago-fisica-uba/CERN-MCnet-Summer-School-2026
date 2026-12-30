#pragma once
// RAMBO for massless particles [Kleiss, Stirling, Ellis, Comput. Phys. Commun. 40 (1986) 359].

#include <cmath>
#include <cstddef>

#include "portability.h"

namespace rambo {

constexpr double kPi = 3.14159265358979323846;

// Beam energy fractions, collider energy and multiplicity.
struct Kinematics {
  int n_particles;
  double e_cms;
  double x1, x2;
};

// Volume of n-body massless phase space, int delta^4(P - sum p) prod d^4p delta(p^2) theta(E), for P^2 = s.
HOST_DEVICE inline double phase_space_volume(int n, double s) {
  double volume = kPi / 2;
  for (int k = 2; k < n; ++k) volume *= kPi / 2 * s / (k * (k - 1.0));
  return volume;
}

// Turn 4n uniform numbers into n momenta that add up to the momentum of the incoming partons.
template <class Indexer>
HOST_DEVICE inline void fill_event(double* p, const double* r, const Indexer& at, std::size_t event,
                                   const Kinematics& kin) {
  double total[4] = {0, 0, 0, 0};
  for (int i = 0; i < kin.n_particles; ++i) {  // isotropic, energy distribution E exp(-E)
    const double cos_theta = 2 * r[at(event, i, 0)] - 1;
    const double sin_theta = std::sqrt((1 - cos_theta) * (1 + cos_theta));
    const double phi = 2 * kPi * r[at(event, i, 1)];
    const double energy = -std::log(r[at(event, i, 2)] * r[at(event, i, 3)]);
    const double q[4] = {energy, energy * sin_theta * std::cos(phi), energy * sin_theta * std::sin(phi),
                         energy * cos_theta};
    for (int c = 0; c < 4; ++c) {
      p[at(event, i, c)] = q[c];
      total[c] += q[c];
    }
  }

  // Boost to the rest frame of the sum and rescale to the partonic energy.
  const double mass = std::sqrt(total[0] * total[0] - total[1] * total[1] - total[2] * total[2] - total[3] * total[3]);
  const double b[3] = {-total[1] / mass, -total[2] / mass, -total[3] / mass};
  const double gamma = total[0] / mass;
  const double a = 1 / (1 + gamma);
  const double scale = std::sqrt(kin.x1 * kin.x2) * kin.e_cms / mass;
  // Boost along the beam from the partonic to the collider frame.
  const double root = 2 * std::sqrt(kin.x1 * kin.x2);
  const double cosh_y = (kin.x1 + kin.x2) / root, sinh_y = (kin.x1 - kin.x2) / root;

  for (int i = 0; i < kin.n_particles; ++i) {
    const double q[4] = {p[at(event, i, 0)], p[at(event, i, 1)], p[at(event, i, 2)], p[at(event, i, 3)]};
    const double bq = b[0] * q[1] + b[1] * q[2] + b[2] * q[3];
    const double shift = q[0] + a * bq;
    const double energy = scale * (gamma * q[0] + bq);
    const double pz = scale * (q[3] + b[2] * shift);
    p[at(event, i, 0)] = cosh_y * energy + sinh_y * pz;
    p[at(event, i, 1)] = scale * (q[1] + b[0] * shift);
    p[at(event, i, 2)] = scale * (q[2] + b[1] * shift);
    p[at(event, i, 3)] = cosh_y * pz + sinh_y * energy;
  }
}

// Weight of an event, computed from its total momentum.
template <class Indexer>
HOST_DEVICE inline double event_weight(const double* p, const Indexer& at, std::size_t event, int n_particles) {
  double total[4] = {0, 0, 0, 0};
  for (int i = 0; i < n_particles; ++i)
    for (int c = 0; c < 4; ++c) total[c] += p[at(event, i, c)];
  const double s = total[0] * total[0] - total[1] * total[1] - total[2] * total[2] - total[3] * total[3];
  return phase_space_volume(n_particles, s);
}

HOST_DEVICE inline double transverse_momentum(double px, double py) { return std::sqrt(px * px + py * py); }

// Rapidity of a massless particle, without the cancellation of E - |pz| in the forward region.
HOST_DEVICE inline double rapidity(double energy, double px, double py, double pz) {
  const double y = std::log((energy + std::fabs(pz)) / transverse_momentum(px, py));
  return pz < 0 ? -y : y;
}

}  // namespace rambo

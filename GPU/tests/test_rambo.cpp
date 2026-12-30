// Checks of the code shared by all backends. Prints one line per multiplicity and fails if a check does.
// With an argument, writes to that file the numbers of memory sectors read by one load of 32 GPU threads.

#include <algorithm>
#include <cmath>
#include <cstdio>
#include <fstream>
#include <set>
#include <vector>

#include "indexing.h"
#include "kernels.h"

namespace {

int failures = 0;

void require(bool ok, const char* what) {
  if (!ok) {
    std::printf("FAILED: %s\n", what);
    ++failures;
  }
}

// Known answers distributed with the Random123 library.
void test_philox() {
  const auto matches = [](const Philox& x, std::uint32_t a, std::uint32_t b, std::uint32_t c, std::uint32_t d) {
    return x.word[0] == a && x.word[1] == b && x.word[2] == c && x.word[3] == d;
  };
  const std::uint32_t f = 0xffffffffu;
  require(matches(Philox(0, 0, 0, 0, 0, 0), 0x6627e8d5, 0xe169c58d, 0xbc57ac4c, 0x9b00dbd8), "philox, zeros");
  require(matches(Philox(f, f, f, f, f, f), 0x408f276d, 0x41c83b0e, 0xa20bc7c6, 0x6d5451fd), "philox, ones");
  require(matches(Philox(0x243f6a88, 0x85a308d3, 0x13198a2e, 0x03707344, 0xa4093822, 0x299f31d0), 0xd16cfe09,
                  0x94fdcceb, 0x5001e420, 0x24126ea1), "philox, digits of pi");
}

// Every number has its own place.
template <class Indexer>
void test_indexer(const char* name) {
  const Indexer at{37, 5};
  std::set<std::size_t> used;
  for (std::size_t e = 0; e < 37; ++e)
    for (int i = 0; i < 5; ++i)
      for (int c = 0; c < 4; ++c) used.insert(at(e, i, c));
  require(used.size() == 740 && *used.rbegin() == 739, name);
}

template <class Indexer>
std::vector<double> generate(std::size_t n, const rambo::Kinematics& kin, const Indexer& at) {
  std::vector<double> r(4 * n * kin.n_particles), p(r.size());
  const FillRandom<Indexer> random{r.data(), at, 0, 7};
  const FillMomenta<Indexer> momenta{p.data(), r.data(), at, kin};
  for (std::size_t e = 0; e < n; ++e) {
    random(e);
    momenta(e);
  }
  return p;
}

void test_events(const rambo::Kinematics& kin) {
  const std::size_t n = 200000;
  const int m = kin.n_particles;
  const StructOfArrays soa{n, m};
  const ArrayOfStructs aos{n, m};
  const auto p = generate(n, kin, soa), q = generate(n, kin, aos);
  const double half = kin.e_cms / 2;
  const double beam[4] = {half * (kin.x1 + kin.x2), 0, 0, half * (kin.x1 - kin.x2)};
  const double s = kin.x1 * kin.x2 * kin.e_cms * kin.e_cms;
  double conservation = 0, mass_shell = 0, weight = 0;
  bool same = true;
  for (std::size_t e = 0; e < n; ++e) {
    for (int c = 0; c < 4; ++c) {
      double sum = -beam[c];
      for (int i = 0; i < m; ++i) {
        sum += p[soa(e, i, c)];
        same = same && p[soa(e, i, c)] == q[aos(e, i, c)];
      }
      conservation = std::max(conservation, std::fabs(sum) / beam[0]);
    }
    for (int i = 0; i < m; ++i) {
      const double E = p[soa(e, i, 0)], x = p[soa(e, i, 1)], y = p[soa(e, i, 2)], z = p[soa(e, i, 3)];
      mass_shell = std::max(mass_shell, std::fabs(E * E - x * x - y * y - z * z) / (beam[0] * beam[0]));
    }
    weight = std::max(weight, std::fabs(rambo::event_weight(p.data(), soa, e, m) / rambo::phase_space_volume(m, s) - 1));
  }
  std::printf("n = %d, x1 = %.1f, x2 = %.1f: |sum p - P|/E < %.1e, |p^2|/E^2 < %.1e, |w/V - 1| < %.1e\n", m, kin.x1,
              kin.x2, conservation, mass_shell, weight);
  require(same, "same events in both layouts");
  // Rounding errors grow as gamma^2 of the internal boost, which is unbounded when all the q are collinear.
  const double tolerance = m == 2 ? 1e-9 : 1e-11;
  require(conservation < tolerance && mass_shell < tolerance && weight < tolerance, "kinematics");
}

// Memory is moved in sectors of 32 bytes. Count those touched when 32 threads load the same component.
template <class Indexer>
std::size_t sectors(int n_particles) {
  const Indexer at{10240, n_particles};
  std::set<std::size_t> touched;
  for (std::size_t thread = 0; thread < 32; ++thread) touched.insert(at(thread, 0, 0) * sizeof(double) / 32);
  return touched.size();
}

}  // namespace

int main(int argc, char** argv) {
  test_philox();
  test_indexer<ArrayOfStructs>("array of structs");
  test_indexer<StructOfArrays>("struct of arrays");
  for (int n = 2; n <= 8; ++n) test_events({n, 1000.0, 1.0, 1.0});
  test_events({4, 13000.0, 0.3, 0.1});
  if (argc > 1) {
    std::ofstream out(argv[1]);
    out << "n,aos,soa\n";
    for (int n = 2; n <= 8; ++n)
      out << n << ',' << sectors<ArrayOfStructs>(n) << ',' << sectors<StructOfArrays>(n) << '\n';
  }
  std::printf(failures ? "%d checks failed\n" : "all checks passed\n", failures);
  return failures != 0;
}

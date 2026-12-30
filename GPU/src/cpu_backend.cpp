#include <fstream>
#include <iomanip>
#include <vector>

#include "cpu_loops.h"
#include "run.h"

namespace {

// Random numbers and momenta of the events of the first batch, one event per line.
template <class Indexer>
void dump_events(const std::string& path, const Indexer& at, const std::vector<double>& r,
                 const std::vector<double>& p) {
  std::ofstream out(path);
  out << std::setprecision(17);
  for (std::size_t event = 0; event < at.n_events; ++event) {
    for (const auto* values : {&r, &p})
      for (int i = 0; i < at.n_particles; ++i)
        for (int c = 0; c < 4; ++c)
          out << (values == &r && i + c == 0 ? "" : ",") << (*values)[at(event, i, c)];
    out << '\n';
  }
}

template <class Indexer>
Result run(const Config& c, const Indexer& at) {
  Result result(c);
  const std::size_t n = c.batch_size;
  const int threads = c.backend == "openmp" ? c.threads : 1;
  std::vector<double> r(4 * n * c.kin.n_particles), p(r.size()), w(n);
  Task t_random{"random numbers"}, t_momenta{"momenta"}, t_weights{"weights"}, t_histograms{"histograms"};

  Timer wall, timer;
  for (std::size_t batch = 0; batch < c.n_batches; ++batch) {
    timer.reset();
    loop(n, threads, FillRandom<Indexer>{r.data(), at, batch * n, c.seed});
    t_random.add(timer.elapsed());

    timer.reset();
    loop(n, threads, FillMomenta<Indexer>{p.data(), r.data(), at, c.kin});
    t_momenta.add(timer.elapsed());

    timer.reset();
    loop(n, threads, FillWeights<Indexer>{w.data(), p.data(), at});
    t_weights.add(timer.elapsed());

    timer.reset();
    fill_histograms(ParticleBins<Indexer>{p.data(), at, result.y.axis, result.pt.axis}, w, c.histogram_particles(),
                    threads, result.y, result.pt);
    t_histograms.add(timer.elapsed());

    if (batch == 0 && !c.dump.empty()) dump_events(c.dump, at, r, p);
  }
  result.wall = wall.elapsed();
  result.tasks = {t_random, t_momenta, t_weights, t_histograms};
  return result;
}

}  // namespace

Result run_cpu(const Config& c) {
  return with_layout(c, [&](const auto& at) { return run(c, at); });
}

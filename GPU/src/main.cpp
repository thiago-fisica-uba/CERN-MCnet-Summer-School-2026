#include <filesystem>
#include <fstream>
#include <functional>
#include <iomanip>
#include <iostream>
#include <map>
#include <stdexcept>

#include "run.h"

namespace {

const char* const kUsage = R"(usage: rambo [--option value ...]
  --backend serial|openmp|thrust|cuda   --threads N (openmp, thrust)
  --n N            outgoing particles           --ecms E         collider energy in GeV
  --x1 X --x2 X    beam energy fractions        --seed N
  --batch-size N   events per batch             --batches N
  --layout soa|aos                              --particles all|first (entries of the histograms)
  --offload all|momenta  (thrust, cuda)         --histogram sort|atomic (thrust, cuda)
  --rng philox|curand    (curand: cuda)         --sync yes|no (cuda, wait before reading a timer)
  --output PREFIX  write PREFIX_y.csv and PREFIX_pt.csv
  --timing FILE    append the timings to FILE   --dump FILE      write the first batch (serial, openmp)
)";

std::string one_of(const std::string& value, std::initializer_list<const char*> allowed) {
  for (const char* a : allowed)
    if (value == a) return value;
  throw std::invalid_argument("unknown value '" + value + "'");
}

Config parse(int argc, char** argv) {
  Config c;
  const std::map<std::string, std::function<void(const std::string&)>> options{
      {"--backend", [&](auto& v) { c.backend = one_of(v, {"serial", "openmp", "thrust", "cuda"}); }},
      {"--layout", [&](auto& v) { c.layout = one_of(v, {"aos", "soa"}); }},
      {"--offload", [&](auto& v) { c.offload = one_of(v, {"all", "momenta"}); }},
      {"--histogram", [&](auto& v) { c.histogram = one_of(v, {"sort", "atomic"}); }},
      {"--rng", [&](auto& v) { c.rng = one_of(v, {"philox", "curand"}); }},
      {"--sync", [&](auto& v) { c.synchronize = one_of(v, {"yes", "no"}) == "yes"; }},
      {"--particles", [&](auto& v) { c.first_particle_only = one_of(v, {"all", "first"}) == "first"; }},
      {"--threads", [&](auto& v) { c.threads = std::stoi(v); }},
      {"--n", [&](auto& v) { c.kin.n_particles = std::stoi(v); }},
      {"--ecms", [&](auto& v) { c.kin.e_cms = std::stod(v); }},
      {"--x1", [&](auto& v) { c.kin.x1 = std::stod(v); }},
      {"--x2", [&](auto& v) { c.kin.x2 = std::stod(v); }},
      {"--seed", [&](auto& v) { c.seed = static_cast<std::uint32_t>(std::stoul(v)); }},
      {"--batch-size", [&](auto& v) { c.batch_size = std::stoull(v); }},
      {"--batches", [&](auto& v) { c.n_batches = std::stoull(v); }},
      {"--output", [&](auto& v) { c.output = v; }},
      {"--timing", [&](auto& v) { c.timing = v; }},
      {"--dump", [&](auto& v) { c.dump = v; }}};
  for (int i = 1; i < argc; i += 2) {
    const auto option = options.find(argv[i]);
    if (option == options.end() || i + 1 == argc) throw std::invalid_argument(std::string("bad option ") + argv[i]);
    option->second(argv[i + 1]);
  }
  if (c.kin.n_particles < 2 || c.threads < 1 || c.batch_size < 1) throw std::invalid_argument("value out of range");
  return c;
}

Result run(const Config& c) {
  if (c.rng == "curand" && c.backend != "cuda") throw std::invalid_argument("curand needs the cuda backend");
  if (c.backend == "thrust") {
#ifdef WITH_THRUST
    return run_thrust(c);
#endif
  } else if (c.backend == "cuda") {
#ifdef WITH_CUDA
    return run_cuda(c);
#endif
  } else {
    return run_cpu(c);
  }
  throw std::runtime_error("this program was compiled without the " + c.backend + " backend");
}

void append_timing(const Config& c, const Result& result) {
  const bool is_new = !std::filesystem::exists(c.timing);
  std::ofstream out(c.timing, std::ios::app);
  if (is_new) out << "backend,threads,layout,offload,histogram,n,batch_size,batches,task,seconds,best_batch\n";
  auto tasks = result.tasks;
  double best = 0;
  for (const auto& task : tasks) best += task.best;
  tasks.push_back({"total", result.wall, best});
  for (const auto& task : tasks)
    out << c.backend << ',' << c.threads << ',' << c.layout << ',' << c.offload << ',' << c.histogram << ','
        << c.kin.n_particles << ',' << c.batch_size << ',' << c.n_batches << ',' << task.name << ',' << task.total << ','
        << task.best << '\n';
}

}  // namespace

int main(int argc, char** argv) try {
  const Config c = parse(argc, argv);
  const Result result = run(c);
  const double events = static_cast<double>(c.batch_size) * c.n_batches;

  std::cout << c.backend << ", " << c.threads << " thread(s), " << c.layout << ", 2 -> " << c.kin.n_particles << ", "
            << events << " events\n" << std::fixed << std::setprecision(1);
  for (const auto& task : result.tasks)
    std::cout << "  " << std::left << std::setw(16) << task.name << std::right << std::setw(8) << 1e9 * task.total / events
              << " ns per event\n";
  std::cout << "  " << std::left << std::setw(16) << "total" << std::right << std::setw(8) << 1e9 * result.wall / events
            << " ns per event\n";
  if (!c.output.empty()) {
    result.y.write(c.output + "_y.csv");
    result.pt.write(c.output + "_pt.csv");
  }
  if (!c.timing.empty()) append_timing(c, result);
  return 0;
} catch (const std::exception& error) {
  std::cerr << "rambo: " << error.what() << '\n' << kUsage;
  return 1;
}

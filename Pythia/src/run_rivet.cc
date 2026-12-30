// Generate the events described by one or more command files and analyze them with Rivet in memory.
//
// Usage: run_rivet -c card [-c card ...] -o output.yoda.gz [-n events] [-s seed]
//
// The cards accept, besides the settings of Pythia, the list Analysis:rivet and the flag Analysis:ignoreBeams.

#include <chrono>
#include <map>

#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/Pythia8Rivet.h"

int main(int argc, char* argv[]) {
  std::vector<std::string> cards;
  std::map<std::string, std::string> options;
  for (int i = 1; i + 1 < argc; i += 2) {
    if (std::string(argv[i]) == "-c") cards.push_back(argv[i + 1]);
    else options[argv[i]] = argv[i + 1];
  }
  if (cards.empty() || !options.count("-o")) {
    std::cerr << "usage: " << argv[0] << " -c card [-c card ...] -o output.yoda.gz [-n events] [-s seed]" << std::endl;
    return 1;
  }

  Pythia8::Pythia pythia;
  pythia.settings.addWVec("Analysis:rivet", {});
  pythia.settings.addFlag("Analysis:ignoreBeams", false);
  for (const auto& card : cards)
    if (!pythia.readFile(card)) return 1;
  if (options.count("-n")) pythia.readString("Main:numberOfEvents = " + options["-n"]);
  if (options.count("-s")) pythia.readString("Random:setSeed = on");
  if (options.count("-s")) pythia.readString("Random:seed = " + options["-s"]);
  if (!pythia.init()) return 1;

  Pythia8::Pythia8Rivet rivet(pythia, options["-o"]);
  rivet.ignoreBeams(pythia.flag("Analysis:ignoreBeams"));
  for (const auto& name : pythia.settings.wvec("Analysis:rivet")) rivet.addAnalysis(name);

  const int events = pythia.mode("Main:numberOfEvents");
  int failed = 0;
  const auto start = std::chrono::steady_clock::now();
  for (int i = 0; i < events; ++i) {
    if (pythia.next()) rivet();
    else ++failed;
  }
  rivet.done();
  const std::chrono::duration<double> time = std::chrono::steady_clock::now() - start;
  pythia.stat();
  std::cout << "events: " << events - failed << ", failed: " << failed << ", cross section: "
            << pythia.info.sigmaGen() << " +- " << pythia.info.sigmaErr() << " mb, time: " << time.count() << " s" << std::endl;
}

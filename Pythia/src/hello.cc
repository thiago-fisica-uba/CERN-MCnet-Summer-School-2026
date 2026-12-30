// One top-pair event at the LHC: listing of the hard process and a check of the conservation laws.

#include "Pythia8/Pythia.h"

int main() {
  Pythia8::Pythia pythia;
  for (const char* line : {"Beams:eCM = 13600.", "Top:gg2ttbar = on", "Random:setSeed = on", "Random:seed = 1",
                           "Print:quiet = on"})
    pythia.readString(line);
  if (!pythia.init() || !pythia.next()) return 1;

  std::cout << "Pythia " << pythia.settings.parm("Pythia:versionNumber") << std::endl;
  pythia.process.list();

  Pythia8::Vec4 sum;
  double charge = 0.;
  int final = 0;
  for (const auto& p : pythia.event)
    if (p.isFinal()) {
      sum += p.p();
      charge += p.charge();
      ++final;
    }
  std::cout << "entries in the event record: " << pythia.event.size() << ", final particles: " << final << "\n"
            << "sum of momenta [GeV]: " << sum << "sum of charges: " << std::round(charge) << std::endl;
}

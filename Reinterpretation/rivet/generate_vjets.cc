// Z + jets or W + jets events at 13 TeV with Pythia 8, written in HepMC3 format.
// The hardest emission is matrix-element corrected; bosons decay to electrons and muons.
// Usage: generate_vjets Z|W <events> <seed> <output file or FIFO>
#include "Pythia8/Pythia.h"
#include "Pythia8Plugins/HepMC3.h"

int main(int argc, char* argv[]) {
  if (argc != 5) {
    std::cerr << "usage: generate_vjets Z|W <events> <seed> <output>\n";
    return 1;
  }
  const std::string boson = argv[1];
  const int nEvents = std::stoi(argv[2]);

  Pythia8::Pythia pythia;
  pythia.readString("Beams:eCM = 13000.");
  pythia.readString("Random:setSeed = on");
  pythia.readString("Random:seed = " + std::string(argv[3]));
  pythia.readString("Print:quiet = on");
  if (boson == "Z") {
    pythia.readString("WeakSingleBoson:ffbar2gmZ = on");
    pythia.readString("PhaseSpace:mHatMin = 50.");
    pythia.readString("23:onMode = off");
    pythia.readString("23:onIfAny = 11 13");
  } else {
    pythia.readString("WeakSingleBoson:ffbar2W = on");
    pythia.readString("24:onMode = off");
    pythia.readString("24:onIfAny = 11 13");
  }
  if (!pythia.init()) return 1;

  Pythia8::Pythia8ToHepMC toHepMC(argv[4]);
  for (int i = 0; i < nEvents; ++i) {
    if (pythia.next()) toHepMC.writeNextEvent(pythia);
  }
  std::cout << boson << ": sigma = " << 1e9*pythia.info.sigmaGen() << " +- " << 1e9*pythia.info.sigmaErr() << " pb\n";
}

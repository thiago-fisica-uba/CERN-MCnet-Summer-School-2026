// Top-pair production: transverse momentum, rapidity and pseudorapidity of the top quark after the shower, and charged
// multiplicity. Usage: ttbar card output.yoda.gz

#include "Pythia8/Pythia.h"
#include "YODA/Histo.h"
#include "YODA/WriterYODA.h"

int main(int argc, char* argv[]) {
  if (argc != 3) {
    std::cerr << "usage: " << argv[0] << " card output.yoda.gz" << std::endl;
    return 1;
  }
  Pythia8::Pythia pythia;
  if (!pythia.readFile(argv[1]) || !pythia.init()) return 1;

  using YODA::Histo1D;
  Histo1D pt(50, 0., 500., "/ttbar/pt"), eta(50, -7., 7., "/ttbar/eta"), y(50, -7., 7., "/ttbar/y");
  Histo1D charged(80, -1., 799., "/ttbar/charged");  // the number is even, so each bin has five values

  const int events = pythia.mode("Main:numberOfEvents");
  int accepted = 0;
  for (int i = 0; i < events; ++i) {
    if (!pythia.next()) continue;
    ++accepted;
    int top = 0, multiplicity = 0;
    for (int j = 0; j < pythia.event.size(); ++j) {
      const auto& p = pythia.event[j];
      if (p.id() == 6) top = j;  // the last copy is the one that decays
      if (p.isFinal() && p.isCharged()) ++multiplicity;
    }
    const auto& t = pythia.event[top];
    pt.fill(t.pT());
    eta.fill(t.eta());
    y.fill(t.y());
    charged.fill(multiplicity);
  }
  pythia.stat();
  for (Histo1D* h : {&pt, &eta, &y, &charged}) h->scaleW(1. / accepted);
  YODA::WriterYODA::create().write(argv[2], std::vector<YODA::AnalysisObject*>{&pt, &eta, &y, &charged});
}

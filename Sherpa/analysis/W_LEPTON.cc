// Lepton and transverse-mass spectra of W -> l nu with bins narrow enough to resolve the Jacobian edge.
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/FinalState.hh"
#include "Rivet/Projections/LeptonFinder.hh"

namespace Rivet {

  class W_LEPTON : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(W_LEPTON);

    void init() {
      declare(LeptonFinder(0.1, Cuts::abspid == PID::ELECTRON || Cuts::abspid == PID::MUON), "Leptons");
      declare(FinalState(Cuts::abspid == PID::NU_E || Cuts::abspid == PID::NU_MU), "Neutrinos");
      book(_h["pTl"], "lepton_pT", 80, 20.0, 60.0);
      book(_h["mT"], "W_mT", 100, 50.0, 100.0);
      book(_h["mW"], "W_mass", 80, 60.0, 100.0);
      book(_h["pTW"], "W_pT", 100, 0.0, 200.0);
      book(_h["yplus"], "Wplus_y", 25, 0.0, 5.0);
      book(_h["yminus"], "Wminus_y", 25, 0.0, 5.0);
      // Inclusive cross sections per charge, and the same in the ATLAS 13 TeV fiducial region
      book(_c["total_plus"], "total_plus");
      book(_c["total_minus"], "total_minus");
      book(_c["fiducial_plus"], "fiducial_plus");
      book(_c["fiducial_minus"], "fiducial_minus");
    }

    void analyze(const Event& event) {
      const DressedLeptons leptons = apply<LeptonFinder>(event, "Leptons").dressedLeptons(cmpMomByPt);
      const Particles neutrinos = apply<FinalState>(event, "Neutrinos").particlesByPt();
      if (leptons.empty() || neutrinos.empty()) vetoEvent;
      const FourMomentum l = leptons[0].momentum(), nu = neutrinos[0].momentum(), w = l + nu;
      const double mt = sqrt(2 * l.pT() * nu.pT() * (1 - cos(deltaPhi(l, nu))));
      const string charge = leptons[0].charge() > 0 ? "plus" : "minus";

      _c["total_" + charge]->fill();
      _h["y" + charge]->fill(w.absrap());
      _h["pTl"]->fill(l.pT() / GeV);
      _h["mT"]->fill(mt / GeV);
      _h["mW"]->fill(w.mass() / GeV);
      _h["pTW"]->fill(w.pT() / GeV);
      if (l.pT() > 25*GeV && l.abseta() < 2.5 && nu.pT() > 25*GeV && mt > 50*GeV) _c["fiducial_" + charge]->fill();
    }

    void finalize() {
      scale(_h, crossSection() / picobarn / sumOfWeights());
      scale(_c, crossSection() / picobarn / sumOfWeights());
    }

  private:
    map<string, Histo1DPtr> _h;
    map<string, CounterPtr> _c;
  };

  RIVET_DECLARE_PLUGIN(W_LEPTON);
}

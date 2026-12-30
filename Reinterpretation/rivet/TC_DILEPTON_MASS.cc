// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/LeptonFinder.hh"
#include "Rivet/Projections/PromptFinalState.hh"

namespace Rivet {


  /// Invariant mass of the only same-flavor, opposite-charge pair of dressed leptons in the event
  class TC_DILEPTON_MASS : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(TC_DILEPTON_MASS);

    void init() {
      Cut flavor = Cuts::abspid == PID::ELECTRON || Cuts::abspid == PID::MUON;
      if (getOption("LMODE") == "EL") flavor = Cuts::abspid == PID::ELECTRON;
      if (getOption("LMODE") == "MU") flavor = Cuts::abspid == PID::MUON;

      const PromptFinalState bareLeptons(flavor, TauDecaysAs::PROMPT);
      const FinalState photons(Cuts::abspid == PID::PHOTON);
      declare(LeptonFinder(bareLeptons, photons, 0.1, Cuts::pT > 10*GeV && Cuts::abseta < 2.5), "Leptons");

      // the bins are those of the histogram prepared in the tutorial
      book(_mass, "mass_ll", {66., 74., 78., 82., 84., 86., 88., 89., 90., 91.,
                              92., 93., 94., 96., 98., 100., 104., 108., 116.});
      book(_leptons, "n_leptons", 5, -0.5, 4.5);
      book(_pairs, "n_pairs", 4, -0.5, 3.5);
    }

    void analyze(const Event& event) {
      const DressedLeptons leptons = apply<LeptonFinder>(event, "Leptons").dressedLeptons();

      double mass = 0;
      size_t nPairs = 0;
      for (size_t i = 0; i < leptons.size(); ++i) {
        for (size_t j = i + 1; j < leptons.size(); ++j) {
          if (leptons[i].pid() != -leptons[j].pid()) continue;  // same flavor and opposite charge
          ++nPairs;
          mass = (leptons[i].momentum() + leptons[j].momentum()).mass();
        }
      }

      _leptons->fill(leptons.size());
      _pairs->fill(nPairs);
      if (nPairs == 1) _mass->fill(mass/GeV);
    }

    void finalize() {
      const double pbPerWeight = crossSection()/picobarn/sumOfWeights();
      scale(_mass, pbPerWeight);
      scale(_leptons, pbPerWeight);
      scale(_pairs, pbPerWeight);
    }

  private:

    Histo1DPtr _mass, _leptons, _pairs;

  };


  RIVET_DECLARE_PLUGIN(TC_DILEPTON_MASS);

}

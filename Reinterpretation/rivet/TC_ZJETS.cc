// -*- C++ -*-
#include "Rivet/Analysis.hh"
#include "Rivet/Projections/DileptonFinder.hh"
#include "Rivet/Projections/FastJets.hh"
#include "Rivet/Projections/SmearedJets.hh"

namespace Rivet {


  /// Jets and b-jets produced with a Z boson, at particle level or after the ATLAS Run 2 jet response
  class TC_ZJETS : public Analysis {
  public:

    RIVET_DEFAULT_ANALYSIS_CTOR(TC_ZJETS);

    void init() {
      Cut flavor = Cuts::abspid == PID::ELECTRON || Cuts::abspid == PID::MUON;
      if (getOption("LMODE") == "EL") flavor = Cuts::abspid == PID::ELECTRON;
      if (getOption("LMODE") == "MU") flavor = Cuts::abspid == PID::MUON;
      declare(DileptonFinder(91.2*GeV, 0.1, flavor && Cuts::pT > 10*GeV && Cuts::abseta < 2.5,
                             Cuts::massIn(80*GeV, 100*GeV)), "Z");

      // The detector-level jets are the particle-level ones with their momentum smeared and new b-tags: 77% efficiency
      // for b-jets, mistag rates of 1/5 for c-jets and 1/112 for light jets.
      const FastJets particleJets(FinalState(Cuts::abseta < 4.9), JetAlg::ANTIKT, 0.4,
                                  JetMuons::NONE, JetInvisibles::NONE);
      if (getOption("LEVEL") == "DETECTOR") {
        declare(SmearedJets(particleJets, JET_SMEAR_ATLAS_RUN2, JET_BTAG_EFFS(0.77, 1/5., 1/112.)), "Jets");
      } else {
        declare(particleJets, "Jets");
      }
      _removeLeptonJets = getOption("OVERLAP") == "REMOVE";

      book(_mass, "mass_ll", 40, 80., 100.);
      book(_nJets, "n_jets", 21, -0.5, 20.5);
      book(_ht, "ht", {0., 10., 20., 30., 40., 50., 60., 80., 100., 125., 150., 200., 250., 300., 400., 500., 700., 1000.});
      book(_leadingPt, "leading_jet_pt", {10., 15., 20., 25., 30., 40., 50., 65., 80., 100., 130., 170., 220., 300., 500.});
      book(_nBJets, "n_bjets", 5, -0.5, 4.5);
    }

    void analyze(const Event& event) {
      const DileptonFinder& z = apply<DileptonFinder>(event, "Z");
      if (z.bosons().size() != 1) vetoEvent;

      Jets jets = apply<JetFinder>(event, "Jets").jetsByPt(Cuts::pT > 10*GeV && Cuts::absrap < 4.5);
      if (_removeLeptonJets) idiscardIfAnyDeltaRLess(jets, z.constituents(), 0.4);
      const Jets bJets = select(jets, hasBTag(Cuts::pT > 5*GeV, 0.3));

      _mass->fill(z.bosons()[0].mass()/GeV);
      _nJets->fill(jets.size());
      _nBJets->fill(bJets.size());
      _ht->fill(sum(jets, Kin::pT, 0.0)/GeV);
      if (!jets.empty()) _leadingPt->fill(jets[0].pT()/GeV);
    }

    void finalize() {
      const double pbPerWeight = crossSection()/picobarn/sumOfWeights();
      for (Histo1DPtr h : {_mass, _nJets, _ht, _leadingPt, _nBJets}) scale(h, pbPerWeight);
    }

  private:

    bool _removeLeptonJets = false;
    Histo1DPtr _mass, _nJets, _ht, _leadingPt, _nBJets;

  };


  RIVET_DECLARE_PLUGIN(TC_ZJETS);

}

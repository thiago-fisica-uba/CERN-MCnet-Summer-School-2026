# Herwig: Drell-Yan, minimum bias, dijets and photon collisions

A study with Herwig 7.3: the two parton showers and hadronization in $pp\to e^+e^-$, NLO matching with Matchbox (MC@NLO and POWHEG, with both showers), minimum bias at
7 TeV (color reconnection, diffraction, strangeness), dijets from a Les Houches file, and $\gamma\gamma\to\ell^+\ell^-$. The results are in [`herwig.ipynb`](herwig.ipynb). The
cross sections are checked with independent integrations and the samples are compared with ATLAS and CMS data from Rivet.

| Path | Content |
|---|---|
| `cards/` | Fragments of Herwig input, combined by `run_all.sh`, and the MadGraph scripts (`.mg5`) |
| `run_all.sh` | Reproduces all the runs, or only the ones named as arguments |
| `collect.py` | Copies the histograms and cross sections of each run to `data/` |
| `make_pdf_sets.py` | Makes LHAPDF sets with a photon, and an LO set, from the grids that Pythia 8 ships |
| `data/` | Histograms (YODA) and `cross_sections.csv` |

To repeat a run, with Herwig, Rivet and MadGraph5_aMC@NLO in the path:

    python make_pdf_sets.py $(pythia8-config --datadir)/pdfdata sets
    export LHAPDF_DATA_PATH=$PWD/sets:$(lhapdf-config --datadir)
    ./run_all.sh dy_hard dy_angular   # or no argument for everything, several hours on one core

The runs used Herwig 7.3.0, Rivet 4.1.5 and MadGraph5_aMC@NLO 3.5.7 from conda-forge. The default PDF sets, CT14lo and CT14nlo, are not part of this installation, and Herwig cannot load its own
repository without them. `run_all.sh` makes a new repository with NNPDF31_nnlo_as_0118_mc. The tune of the multiple interactions was fitted with CT14lo, so this is not the default
tune; the notebook measures the effect. Matchbox has no built-in amplitude for $\gamma\gamma\to\ell^+\ell^-$ or $Z$+jet at NLO.

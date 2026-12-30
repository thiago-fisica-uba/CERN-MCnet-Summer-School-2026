# Sherpa: top pairs and W bosons at 13 TeV

A study of the steps of a full simulation with Sherpa 3: hard matrix element, decays of unstable particles, parton shower, merging with one more jet (CKKW),
MC@NLO matching, hadronization and multiple interactions. The results are in [`sherpa.ipynb`](sherpa.ipynb). The leading-order cross sections of both
processes are checked with an independent integration, and the samples are compared with ATLAS data from Rivet.

| Path | Content |
|---|---|
| `cards/` | Run cards. They are combined on the command line: `common.yaml` first, then the process and the options |
| `run_all.sh` | Reproduces all the runs, or only the ones named as arguments |
| `collect.py` | Copies histograms, cross sections and event records of each run to `data/` |
| `analysis/W_LEPTON.cc` | Rivet analysis with narrow bins at the Jacobian edge of the W |
| `data/` | Histograms (YODA), `cross_sections.csv`, printed events and Feynman graphs |

To repeat a run, with Sherpa 3, Rivet 4, a C++ compiler and cmake in the path:

    ./run_all.sh w_lo          # or no argument for everything, several hours on one core
    WORK=/scratch ./run_all.sh # to keep the working files somewhere else

The runs used Sherpa 3.0.0 and Rivet 4.1.5 from conda-forge. That build has no Rivet interface, so the events go through a named pipe. The PDF set is the
central member of NNPDF31_nnlo_as_0118_mc instead of Sherpa's default PDF4LHC21, which was not available. For the same reason there is no PDF error
band; the notebook compares with the CT14 central fits instead.

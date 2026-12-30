# Reinterpretation with MadGraph, Rivet and Contur

A Z' boson followed from its Lagrangian to an exclusion limit, with Drell-Yan pairs as background. The physics and all the
results are in [`reinterpretation.ipynb`](reinterpretation.ipynb).

| Path | Content |
|---|---|
| `madgraph/*.mg5` | command scripts: tutorial process, Drell-Yan and cuts, the four syntaxes, Z' model checks, mass scan, shower, grid |
| `madgraph/collect.py`, `madgraph/results/` | reduction of the runs to cross sections, mass histograms and banners (with the full cards) |
| `leading_order.py` | independent LO cross sections and widths with LHAPDF |
| `rivet/TC_DILEPTON_MASS.*`, `rivet/TC_ZJETS.*` | Rivet 4 analyses (options `LMODE`, `LEVEL`, `OVERLAP`) |
| `rivet/generate_vjets.cc`, `rivet/data/` | Pythia 8 generator of W and Z events, and the resulting histograms |
| `contur/run_contur.sh` | Rivet and Contur on the signal samples and on the grid |
| `contur/summarize.py`, `contur/export_dilepton.py`, `contur/results/` | extraction of the exclusions and of the ATLAS dilepton spectrum |

## Reproduce

Versions: MadGraph5_aMC@NLO 3.5.7 with the Pythia 8 interface, Pythia 8.318, Rivet 4.1.5, Contur 3.1.6. All of them are in conda-forge.
The `VPrime_NLO` model is in the data folder of Contur (`share/contur/data/Models/WZPrime`); put a writable copy in a folder of `PYTHONPATH`
and run `set auto_convert_model T` in MadGraph the first time. The LHAPDF set `NNPDF31_nnlo_as_0118_mc` is needed only for the checks.

```sh
# MadGraph: run each script in a work folder mg/, keep its log as NN_name.log and move its output to out_NN_name/
mg5_aMC madgraph/01_drell_yan.mg5 > 01_drell_yan.log
python madgraph/collect.py mg madgraph/results

# Rivet
rivet-build RivetTC.so rivet/TC_DILEPTON_MASS.cc rivet/TC_ZJETS.cc
g++ -O2 -std=c++17 rivet/generate_vjets.cc -o generate_vjets $(pythia8-config --cxxflags --ldflags) -lHepMC3
mass=TC_DILEPTON_MASS jets=TC_ZJETS
analyses=$mass,$mass:LMODE=EL,$mass:LMODE=MU,$jets,$jets:LEVEL=DETECTOR,$jets:OVERLAP=REMOVE
analyses=$analyses,$jets:LMODE=EL,$jets:LMODE=MU,$jets:LMODE=EL:OVERLAP=REMOVE,$jets:LMODE=MU:OVERLAP=REMOVE,$jets:LEVEL=DETECTOR:OVERLAP=REMOVE
mkfifo z.hepmc; ./generate_vjets Z 20000 11 z.hepmc &
rivet --pwd -a $analyses -o Zjets.yoda.gz z.hepmc

# Contur
contur-init
contur/run_contur.sh mg work
python contur/summarize.py work contur/results/exclusions.csv
python contur/export_dilepton.py ATLAS_2019_I1725190.yoda.gz ATLAS_2019_I1725190-Theory.yoda work contur/results/atlas_dilepton.csv
```

`Zjets_5k` is the same run with 5000 events and seed 21, and `Wjets` has 8000 W events. The two files of `ATLAS_2019_I1725190`
are in `share/Rivet` and in `share/contur/data/Theory`: the data and the background in `atlas_dilepton.csv` are those of the ATLAS publication (arXiv:1903.06248).

The HepMC files of the MadGraph-Pythia interface need the cross section passed by hand (`rivet -x`), as `run_contur.sh` does.

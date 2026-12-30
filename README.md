# CERN MCnet Summer School 2026

Worked solutions to the [tutorials of the CERN-MCnet Summer School 2026](https://gitlab.com/hepcedar/mcnet-schools/cern-2026) on Monte Carlo event generators for the LHC.

The repository goes from the inside of an event generator to its use in an analysis. The first section is a parton shower written from scratch and matched to next-to-leading order. The second uses Sherpa 3 to separate the effect of each stage of the simulation and compares the results with LHC data. The last one studies phase-space generation on CPUs and GPUs. The sections on Pythia 8, Herwig 7 and reinterpretation with MadGraph, Rivet and Contur are in progress.

## Contents

| Section | Contents | Main result |
| --- | --- | --- |
| [Parton-Shower](Parton-Shower) | Dipole shower for $e^+e^-\to$ hadrons, scale weights, matrix-element correction, POWHEG and MC@NLO | Agrees with Sherpa in $y_{23}$ to $y_{56}$; both matchings give $\sigma_\mathrm{NLO}=44.1$ nb |
| [Sherpa](Sherpa) | Top pairs and W bosons at 13 TeV: gauge invariance, CKKW merging, MC@NLO, scale and PDF variations, W mass | W cross section of 20.5 nb per lepton flavor at NLO; ATLAS measures $20.64\pm0.70$ nb |
| [GPU](GPU) | RAMBO phase space in C++ with serial, OpenMP, Thrust and CUDA backends | Agrees with exact spectra for 2 to 8 particles; the CUDA kernels compile but were not run |

Each folder has a notebook with the analysis, the run cards or the source code, a `data/` folder with the output of the runs, and a README that explains how to repeat them.

## Data

The event samples were generated for this repository. Only histograms, cross sections and small tables are stored, because the events are too large and can be produced again with the scripts of each folder.

The measurements used for comparison come from Rivet, which distributes the HepData records of the ATLAS and CMS publications. One file is not mine: `Parton-Shower/data/reference_sherpa.yoda` is the reference histogram file of the tutorial (GPLv3).

## Running the code

The notebooks read the files in `data/`, so they can be run without repeating the simulations. `environment.yml` installs the packages from conda-forge, together with Sherpa and Rivet:

```bash
conda env create -f environment.yml
conda activate mcnet
jupyter lab
```

The commands of each run are in the README of its folder. The samples were generated on a machine with two cores, which limits their size.

## References

- MCnet, *Tutorials of the CERN-MCnet Summer School 2026*, [gitlab.com/hepcedar/mcnet-schools/cern-2026](https://gitlab.com/hepcedar/mcnet-schools/cern-2026).
- E. Bothmann et al., "Event generation with Sherpa 3", *JHEP* 12 (2024) 156, [arXiv:2410.22148](https://arxiv.org/abs/2410.22148).
- C. Bierlich et al., "Robust independent validation of experiment and theory: Rivet version 4", [arXiv:2404.15984](https://arxiv.org/abs/2404.15984).

## Authorship

Author: Corte, Thiago. The exercises are those of the school and are restated here. The code is released under the MIT license, except for the file mentioned in the data section.

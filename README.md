# CERN MCnet Summer School 2026

Worked solutions to the [tutorials of the CERN-MCnet Summer School 2026](https://gitlab.com/hepcedar/mcnet-schools/cern-2026) on Monte Carlo event generators for the LHC.

The repository goes from the inside of an event generator to its use in an analysis. The first section is a parton shower written from scratch and matched to next-to-leading order. The next three use the public generators Pythia 8, Herwig 7 and Sherpa 3 to separate the effect of each stage of the simulation, and compare the results with LHC data. The fifth follows a new-physics model from its Lagrangian to exclusion limits with MadGraph, Rivet and Contur, and the last one studies phase-space generation on CPUs and GPUs.

A short report with the main results is in [`report/report.pdf`](report/report.pdf).

## Contents

| Section | Contents | Main result |
| --- | --- | --- |
| [Parton-Shower](Parton-Shower) | Dipole shower for $e^+e^-\to$ hadrons, scale weights, matrix-element correction, POWHEG and MC@NLO | Agrees with Sherpa in $y_{23}$ to $y_{56}$; both matching methods reproduce $\sigma_\mathrm{NLO}=44.1$ nb |
| [Pythia](Pythia) | Top pairs, minimum bias, LEP 1, photon-photon jets, color reconnection and the $p_T$ of the Z, compared with data through Rivet | The mean $p_T$ at 13 TeV grows by 36 % from 5 to 50 charged particles, by 17 % without color reconnection and by 31 % in the data |
| [Herwig](Herwig) | Drell-Yan with both showers, NLO matching, minimum bias and diffraction, strangeness, dijets and photon-induced leptons | $K=1.141\pm0.004$ for Drell-Yan at NLO; above 50 GeV $p_T(ee)$ needs matching or a matrix-element correction, and stays below the data above 100 GeV |
| [Sherpa](Sherpa) | Top pairs and W bosons at 13 TeV: gauge invariance, CKKW merging, MC@NLO, scale and PDF variations, W mass | W cross section of 20.5 nb per lepton flavor at NLO; ATLAS measures $20.64\pm0.70$ nb |
| [Reinterpretation](Reinterpretation) | MadGraph process syntax, a Z' model, two Rivet analyses, and Contur on a grid in mass and coupling | The sequential Z' is excluded at 2 TeV with a CMS measurement and at 3 TeV with an ATLAS search added |
| [GPU](GPU) | RAMBO phase space in C++ with serial, OpenMP, Thrust and CUDA backends | Agrees with exact spectra for 2 to 8 particles; the CUDA kernels compile but were not run |

Each folder has a notebook with the analysis, the run cards or the source code, a `data/` folder with the output of the runs, and a README that explains how to repeat them.

## Data

The event samples were generated for this repository. Only histograms, cross sections and small tables are stored, because the events are too large and can be produced again with the scripts of each folder.

The measurements used for comparison come from Rivet, which distributes the HepData records of the publications of the LHC and LEP experiments. One file is not mine: `Parton-Shower/data/reference_sherpa.yoda` is the reference histogram file of the tutorial, under the [GPLv3](Parton-Shower/data/COPYING).

## Running the code

The notebooks read the files in `data/`, so they can be run without repeating the simulations. `environment.yml` installs the packages from conda-forge, together with Pythia, Sherpa and Rivet:

```bash
conda env create -f environment.yml
conda activate mcnet
jupyter lab
```

The notebooks of Sherpa and Reinterpretation also read a set of parton densities, which is downloaded with `lhapdf install NNPDF31_nnlo_as_0118_mc`.

To repeat the simulations, Herwig, MadGraph, Contur and PyPy (optional, for the parton shower) need environments of their own, because their dependencies are not compatible with the others:

```bash
conda create -n herwig  -c conda-forge herwig=7.3.0 rivet=4.1.5
conda create -n mg      -c conda-forge mg5amcnlo=3.5.7 mg5amcnlo-pythia8-interface pythia8=8.318
conda create -n contur  -c conda-forge contur=3.1.6 rivet=4.1.5
conda create -n pypy    -c conda-forge pypy3.9
```

The commands of each run are in the README of its folder. The samples were generated on a machine with two cores, which limits their size.

## References

- MCnet, *Tutorials of the CERN-MCnet Summer School 2026*, [gitlab.com/hepcedar/mcnet-schools/cern-2026](https://gitlab.com/hepcedar/mcnet-schools/cern-2026).
- C. Bierlich et al., "A comprehensive guide to the physics and usage of PYTHIA 8.3", [arXiv:2203.11601](https://arxiv.org/abs/2203.11601).
- G. Bewick et al., "Herwig 7.3 release note", [arXiv:2312.05175](https://arxiv.org/abs/2312.05175).
- E. Bothmann et al., "Event generation with Sherpa 3", *JHEP* 12 (2024) 156, [arXiv:2410.22148](https://arxiv.org/abs/2410.22148).
- J. Alwall et al., "The automated computation of tree-level and next-to-leading order differential cross sections, and their matching to parton shower simulations", *JHEP* 07 (2014) 079, [arXiv:1405.0301](https://arxiv.org/abs/1405.0301).
- C. Bierlich et al., "Robust independent validation of experiment and theory: Rivet version 4 release note", [arXiv:2404.15984](https://arxiv.org/abs/2404.15984).
- A. Buckley et al., "Testing new physics models with global comparisons to collider measurements: the Contur toolkit", *SciPost Phys. Core* 4 (2021) 013, [arXiv:2102.04377](https://arxiv.org/abs/2102.04377).

## Authorship

Author: Corte, Thiago. The exercises are those of the school and are restated here. The code is released under the MIT license, except for the file mentioned in the data section.

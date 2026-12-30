# Parton shower and matching

A final-state dipole shower for e+ e- -> hadrons at the Z pole, with renormalization scale weights, a matrix-element correction, and
matching to NLO with POWHEG and MC@NLO. The generator uses only the Python standard library.

| File | Content |
|---|---|
| `parton_shower_and_matching.ipynb` | derivations, tests and comparison of the predictions (needs numpy, scipy and matplotlib) |
| `kinematics.py` | four-vectors and momenta of the dipole branchings |
| `qcd.py` | running coupling, splitting functions, matrix element for q qbar g |
| `event.py` | partons, hard events and conservation checks |
| `hard_process.py` | e+ e- -> gamma*/Z -> q qbar: LO, POWHEG, S and H events of MC@NLO |
| `shower.py` | veto algorithm, scale weights, matrix-element correction |
| `analysis.py` | Durham jet resolutions, reading and writing of YODA files |
| `run_shower.py` | command line program |
| `test_shower.py` | tests, `pytest -q` or `python test_shower.py` (a few seconds) |

The program runs with Python 3.9 or newer, and about three times faster with PyPy:

    pypy3 run_shower.py --mode mcatnlo --events 1000000 --seed 11 --vary 2 --output data/mcatnlo.yoda.gz

`--mode` is `lo`, `mec`, `powheg` or `mcatnlo`. `--mur2 F` runs with alpha_s(F t), and `--vary F` adds weights for 1/F and F.

## Data

| Files in `data/` | Events | Seeds | Options |
|---|---|---|---|
| `mcatnlo` | 1 000 000 | 11 | `--vary 2` |
| `lo`, `mec`, `powheg` | 500 000 | 12, 13, 14 | `--vary 2` |
| `lo_mur2_0.5`, `lo_mur2_2`, `mec_mur2_0.5`, `mec_mur2_2` | 500 000 | 15, 16, 17, 18 | `--mur2 0.5` or `2` |
| `lo_headroom_2` | 500 000 | 19 | `--vary 2 --headroom 2` |
| `lo_alpha_0.01`, `powheg_alpha_0.01`, `mcatnlo_alpha_0.01` | 2 000 000 | 21, 21, 23 | `--loops 0 --alpha-s 0.01` |

`data/reference_sherpa.yoda` is not my work. It is the Sherpa reference (`Sherpa.yoda`) distributed under the GPLv3 with the tutorial
"Introduction to Parton Showers and Matching" of the CERN-MCnet school 2026 (gitlab.com/hepcedar/mcnet-schools/cern-2026), copied here without
changes for the comparison.

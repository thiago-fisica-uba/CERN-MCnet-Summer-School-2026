"""Make LHAPDF sets from the single-member grids that Pythia 8 ships.

usage: python make_pdf_sets.py <pythia pdfdata folder> <output folder>

The grids already have the LHAPDF 6 format and only the .info file is missing. The strong coupling written there is not used by
Herwig, which runs its own.
"""

import shutil
import sys
from pathlib import Path

COMMON = {"Format": "lhagrid1", "DataVersion": 1, "NumMembers": 1, "Particle": 2212, "FlavorScheme": "variable", "NumFlavors": 5,
          "XMin": 1e-9, "XMax": 1.0, "QMax": 1e5, "MUp": 0, "MDown": 0, "MStrange": 0, "AlphaS_Type": "analytic"}
NNPDF = {"Authors": "NNPDF Collaboration", "QMin": 1.65, "MZ": 91.2, "MCharm": 1.51, "MBottom": 4.92, "MTop": 172.5}
SETS = {
    "NNPDF31_nnlo_as_0118_luxqed": NNPDF | {
        "SetDesc": "NNPDF3.1 NNLO with the LUXqed photon", "SetIndex": 325100, "Reference": "arXiv:1712.07053", "OrderQCD": 2,
        "AlphaS_MZ": 0.118, "AlphaS_OrderQCD": 3, "AlphaS_Lambda4": 0.290, "AlphaS_Lambda5": 0.208},
    "NNPDF31_lo_as_0130": NNPDF | {
        "SetDesc": "NNPDF3.1 LO, alphas(MZ) = 0.130", "SetIndex": 315200, "Reference": "arXiv:1706.00428", "OrderQCD": 0,
        "AlphaS_MZ": 0.130, "AlphaS_OrderQCD": 1, "AlphaS_Lambda4": 0.210, "AlphaS_Lambda5": 0.167},
    "CT14qed_proton": {
        "SetDesc": "CT14qed proton, no inelastic photon at the initial scale", "SetIndex": 13300, "Reference": "arXiv:1509.02905",
        "Authors": "C. Schmidt, J. Pumplin, D. Stump, C.-P. Yuan", "OrderQCD": 1, "QMin": 1.295, "MZ": 91.1876, "MCharm": 1.3,
        "MBottom": 4.75, "MTop": 172.0, "AlphaS_MZ": 0.118, "AlphaS_OrderQCD": 2, "AlphaS_Lambda4": 0.326, "AlphaS_Lambda5": 0.226},
}

source, target = map(Path, sys.argv[1:3])
for name, info in SETS.items():
    grid = source / f"{name}_0000.dat"
    with grid.open() as lines:
        while not next(lines).startswith("---"):
            pass
        next(lines), next(lines)
        flavors = [int(word) for word in next(lines).split()]
    (target / name).mkdir(parents=True, exist_ok=True)
    shutil.copy(grid, target / name)
    entries = COMMON | info | {"Flavors": flavors}
    (target / name / f"{name}.info").write_text("".join(f"{key}: {value}\n" for key, value in entries.items()))

"""Write the ATLAS high-mass dilepton spectra of ATLAS_2019_I1725190 in events per bin: data, background fit and Z' signals.

Usage: python export_dilepton.py <Rivet reference yoda> <Contur theory yoda> <work folder of run_contur.sh> <output csv>
"""
import csv
import pathlib
import sys

import yoda

reference, theory = yoda.read(sys.argv[1]), yoda.read(sys.argv[2])
work = pathlib.Path(sys.argv[3])
signals = {"m2000_k1_own_shower": yoda.read(str(work / "zp_mumu.yoda.gz"))}  # muons only, events showered at kl = 1
for folder in sorted((work / "scan").glob("*/????")):
    point = dict(line.split(" = ") for line in (folder / "params.dat").read_text().splitlines())
    signals[f"m{point['mzp']}_k{point['kl']}"] = yoda.read(str(next(folder.glob("*.yoda.gz"))))

with open(sys.argv[4], "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["channel", "low", "high", "data", "background", "background_error", *signals])
    for channel, name in [("ee", "d01-x01-y01"), ("mumu", "d02-x01-y01")]:
        path = f"/ATLAS_2019_I1725190/{name}"
        fit = theory["/THY" + path].points()
        for i, b in enumerate(reference["/REF" + path].bins()):
            scale = b.dVol() / 10  # the published spectra are events per 10 GeV
            events = [list(s[path].bins())[i].val() * scale for s in signals.values()]
            writer.writerow([channel, b.xMin(), b.xMax(), f"{b.val() * scale:.4g}", f"{fit[i].y() * scale:.4g}",
                             f"{fit[i].yErrAvg() * scale:.3g}", *(f"{x:.4g}" for x in events)])

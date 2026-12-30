"""Reduce the MadGraph output to small tables: cross sections, invariant mass histograms and a few banners.

Usage: python collect.py <folder with the logs and the MadGraph process folders> <results folder>
"""
import csv
import gzip
import pathlib
import re
import shutil
import sys

import numpy as np

RESULT = re.compile(r"Results Summary for run: (\S+) tag: \S+ ===\s+Cross-section :\s+(\S+) \+- (\S+) pb\s+Nb of events :\s+(\d+)")
SETTINGS = ["pdlabel", "lhaid", "scalefact", "ptl", "etal", "drll", "mmll", "bwcutoff", "cut_decays", "sde_strategy"]
SM_EDGES = np.arange(0, 301.0)            # 1 GeV bins
ZPRIME_EDGES = np.arange(0, 3001.0, 20)   # 20 GeV bins


def parse_banner(path):
    text = path.read_text()
    card = {k: re.search(rf"^\s*(\S+)\s*=\s*{k}\b", text, re.M) for k in SETTINGS}
    row = {k: m.group(1) if m else "" for k, m in card.items()}
    zprime = re.search(r"^\s*32\s+(\S+)\s+#\s*mzp", text, re.M | re.I)
    if zprime:
        row["mzp"] = float(zprime.group(1))
        row["kl"] = float(re.search(r"^\s*1\s+(\S+)\s+#\s*kl", text, re.M | re.I).group(1))
        row["wzp"] = float(re.search(r"^DECAY\s+32\s+(\S+)", text, re.M).group(1))
    return row


def dilepton_masses(path):
    """Invariant mass of the two final-state leptons of every event of a Les Houches file."""
    masses = []
    momentum = None
    with gzip.open(path, "rt") as lines:
        for line in lines:
            if line.startswith("<event"):
                momentum = np.zeros(4)
            elif line.startswith("</event"):
                px, py, pz, e = momentum
                masses.append(np.sqrt(max(e * e - px * px - py * py - pz * pz, 0)))
                momentum = None
            elif momentum is not None:
                f = line.split()
                if len(f) == 13 and f[1] == "1" and abs(int(f[0])) in (11, 13):
                    momentum += [float(x) for x in f[6:10]]
    return np.array(masses)


source, results = map(pathlib.Path, sys.argv[1:3])
rows, histograms = [], []
for log in sorted(source.glob("0*.log")):
    folder = source / f"out_{log.stem}"
    sections = re.split(r"\n(?=.*Generating \d+ events with run name)", re.sub(r"\x1b\[[\d;]*m", "", log.read_text()))
    measured = dict.fromkeys(m for s in sections for m in RESULT.findall(s))  # showered runs are reported twice
    outputs = {}
    for banner in folder.glob("*/Events/*/*_banner.txt"):
        outputs.setdefault(banner.parent.name, []).append(banner)
    for run, sigma, error, n in measured:
        for banner in outputs[run]:
            weight = float(re.search(r"Integrated weight \(pb\)\s*:\s*(\S+)", banner.read_text()).group(1))
            if abs(weight / float(sigma) - 1) < 2e-3:
                break
        else:
            raise RuntimeError(f"no banner matches {run} in {log.name}")
        process = banner.parents[2].name
        rows.append({"process": process, "run": run, "sigma_pb": sigma, "error_pb": error, "events": n} | parse_banner(banner))
        events = banner.parent / "unweighted_events.lhe.gz"
        if "onshell" in process or "shower" in process or "grid" in process:
            continue
        edges = ZPRIME_EDGES if process.startswith("zp") else SM_EDGES
        counts = np.histogram(dilepton_masses(events), edges)[0]
        histograms += [[process, run, lo, hi, c] for lo, hi, c in zip(edges, edges[1:], counts) if c]

results.mkdir(exist_ok=True)
with open(results / "cross_sections.csv", "w", newline="") as f:
    writer = csv.DictWriter(f, ["process", "run", "sigma_pb", "error_pb", "events", *SETTINGS, "mzp", "kl", "wzp"])
    writer.writeheader()
    writer.writerows(rows)
with open(results / "mll_histograms.csv", "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["process", "run", "low", "high", "events"])
    writer.writerows(histograms)
for process, run in [("dy", "default"), ("zp_mumu", "scan_scan_04"), ("zp_onshell", "scan_scan_04")]:
    [banner] = source.glob(f"out_*/{process}/Events/{run}/*_banner.txt")
    shutil.copy(banner, results / f"banner_{process}_{run}.txt")

"""Store one run: cleaned histograms and the cross sections of the .out file."""

import csv
import re
import sys
from pathlib import Path

name, work, data, seed, asked, tag = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), *sys.argv[4:7]
stem = f"{name}-S{seed}" + (f"-{tag}" if tag else "")
text = (work / f"{stem}.out").read_text()


def number(value):
    """Turn 1.75(3)e+00 into (1.75, 0.03)."""
    if "(" not in value:  # Les Houches files with one weight have no error here
        return float(value), 0.0
    mantissa, digits, exponent = re.fullmatch(r"(-?[\d.]+)\((\d+)\)(?:e([+-]\d+))?", value).groups()
    decimals = len(mantissa.partition(".")[2])
    scale = 10.0 ** int(exponent or 0)
    return float(mantissa) * scale, int(digits) * 10.0**-decimals * scale


rows = []
line = r"^(Total \(from generated events\):|Total:|ME\S+)\s+(\d+)\s+(\d+)\s+(-?[\d.]+(?:\(\d+\))?(?:e[+-]\d+)?)\s*$"
for label, events, attempts, value in re.findall(line, text, re.M):
    sigma, error = number(value)
    rows.append([name, seed, asked, "total" if label.startswith("Total") else label, events, attempts, f"{sigma:.6g}", f"{error:.2g}"])

table = data / "cross_sections.csv"
old = list(csv.reader(table.open()))[1:] if table.exists() else []
with table.open("w", newline="") as out:
    writer = csv.writer(out)
    writer.writerow(["run", "seed", "requested", "contribution", "events", "attempts", "sigma_nb", "error_nb"])
    writer.writerows([row for row in old if row[:3] != [name, seed, asked]] + rows)

if (work / f"{stem}.yoda").exists():
    import yoda
    histograms = yoda.read(str(work / f"{stem}.yoda"))
    keep = [h for path, h in histograms.items() if "/TMP/" not in path and ("/RAW/" not in path or path == "/RAW/_EVTCOUNT")]
    yoda.write(keep, str(data / f"{name}{'_' + tag if tag else ''}.yoda.gz"))

"""Store the results of one run: cleaned histograms, cross sections, and the log of the one-event runs."""

import csv
import re
import shutil
import sys
from pathlib import Path

name, folder, work, data = sys.argv[1], Path(sys.argv[2]), Path(sys.argv[3]), Path(sys.argv[4])
log = re.sub(r"\x1b\[[0-9;?]*[A-Za-z]", "", (work / "logs" / f"{name}.log").read_text(errors="replace"))
log = log.replace("\r", "\n")

rows = []
for process, value, error in re.findall(r"^(\d_\d\S*) : (\S+) pb \+- \( (\S+) pb", log, re.M):
    rows.append([name, "integration", process, value, error])
for label, value, error in re.findall(r"^│ (\S.*?)\s{2,}(\S+)\s+\S+ %\s+(\S+)\s+\S+ % │", log, re.M):
    rows.append([name, "events", label, value, error])

new = {tuple(row[:2]) for row in rows}  # a run that reads a stored integral does not print it again
table = data / "cross_sections.csv"
old = list(csv.reader(table.open()))[1:] if table.exists() else []
with table.open("w", newline="") as out:
    writer = csv.writer(out)
    writer.writerow(["run", "source", "process or variation", "sigma_pb", "error_pb"])
    writer.writerows([row for row in old if tuple(row[:2]) not in new] + rows)

if (work / f"{name}.yoda.gz").exists():
    import yoda
    histograms = yoda.read(str(work / f"{name}.yoda.gz"))
    raw = re.compile(r"/RAW/(_EVTCOUNT|MC_FSPARTICLES.*/Mult)")  # needed for effective events and unbinned means
    keep = [h for path, h in histograms.items()
            if "[EXTRA__" not in path and "/TMP/" not in path and ("/RAW/" not in path or raw.match(path))]
    yoda.write(keep,
               str(data / f"{name}.yoda.gz"))
if name.startswith("record_") or name == "w_no_selector":
    lines = [line for line in log.split("\n") if "elapsed" not in line and "left )" not in line]
    (data / "records" / f"{name}.txt").write_text("\n".join(lines))
    if (folder / "graphs").exists():
        shutil.copytree(folder / "graphs", data / "graphs" / folder.name, dirs_exist_ok=True)

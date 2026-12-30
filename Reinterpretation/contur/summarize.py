"""Extract the exclusions stored by Contur in its result data bases into one csv file.

Usage: python summarize.py <work folder of run_contur.sh> <output csv>
"""
import csv
import pathlib
import sqlite3
import sys

work, output = map(pathlib.Path, sys.argv[1:3])
rows = []
for path in sorted(work.glob("*/contur_run.db")):
    sample, data = path.parent.name.rsplit("_", 1)
    with sqlite3.connect(path) as db:
        for run, point, kind, combined in db.execute("select id, model_point_id, stat_type, combined_exclusion from run"):
            parameters = dict(db.execute("select name, value from parameter_value where model_point_id = ?", (point,)))
            common = [sample, data, parameters.get("mzp", 2000.0), parameters.get("kl", 1.0), kind]
            rows.append([*common, "combined", combined, "", ""])
            for pool in db.execute("select pool_name, exclusion, llr, histos from exclusions where run_id = ?", (run,)):
                rows.append([*common, *pool])

with open(output, "w", newline="") as f:
    writer = csv.writer(f)
    writer.writerow(["sample", "data", "mzp", "kl", "background", "pool", "exclusion", "llr", "histograms"])
    writer.writerows(sorted(rows))

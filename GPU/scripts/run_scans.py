"""Run the programs and write the tables used by gpu_phase_space.ipynb.

usage: python3 scripts/run_scans.py BUILD_DIR [events|timings] [repetitions]
"""
import collections
import csv
import pathlib
import statistics
import subprocess
import sys
import tempfile

build = pathlib.Path(sys.argv[1]).resolve()
what = sys.argv[2] if len(sys.argv) > 2 else "all"
repetitions = int(sys.argv[3]) if len(sys.argv) > 3 else 10
data = pathlib.Path(__file__).resolve().parent.parent / "data"
PARTICLES = 10080  # per batch in the scan of the multiplicity: divisible by 2 ... 10, and the data fit in the cache
scratch = pathlib.Path(tempfile.mkdtemp())


def rambo(program="rambo", **options):
    arguments = [text for key, value in options.items() for text in (f"--{key.replace('_', '-')}", str(value))]
    subprocess.run([build / program, *arguments], check=True, stdout=subprocess.DEVNULL)


def write(path, header, rows):
    with open(data / path, "w", newline="") as f:
        csv.writer(f, lineterminator="\n").writerows([header, *rows])


def events():
    """Histograms, a sample of events and the memory pattern."""
    million = dict(batch_size=10000, batches=100)
    runs = {f"first, n = {n}": dict(n=n, particles="first", seed=n, **million) for n in range(2, 9)}
    for n in range(2, 9):  # independent and ten times larger
        runs[f"first, n = {n}, large"] = dict(n=n, particles="first", seed=100 + n, batch_size=10000, batches=1000)
    runs["all, n = 2"] = dict(n=2, seed=20, **million)
    if (build / "rambo_thrust").exists():
        for histogram in ("sort", "atomic"):
            runs[f"all, n = 2, thrust {histogram}"] = dict(program="rambo_thrust", backend="thrust", threads=2, n=2,
                                                           seed=20, histogram=histogram, **million)
    runs["boosted, n = 4"] = dict(n=4, particles="first", seed=21, ecms=13000, x1=0.3, x2=0.1, **million)
    rows = []
    for name, options in runs.items():
        rambo(output=scratch / "h", **options)
        for observable in ("y", "pt"):
            with open(scratch / f"h_{observable}.csv") as f:
                rows += [[name, observable, *line] for line in list(csv.reader(f))[1:]]
    write("histograms.csv", ["run", "observable", "low", "high", "sumw", "sumw2"], rows)
    rambo(n=4, batch_size=200, batches=1, dump=data / "events_n4.csv", seed=3)
    subprocess.run([build / "test_rambo", data / "memory_sectors.csv"], check=True)


def timings():
    """Best and median time of each task over interleaved repetitions, in ns per event."""
    configurations = []
    for layout in ("aos", "soa"):
        for batch in (1, 10, 100, 1000, 10**4, 10**5):
            configurations.append(dict(n=4, layout=layout, batch_size=batch, batches=max(20, 20000 // batch)))
    for n in (2, 10):
        for layout, batch in (("aos", 200), ("soa", 200), ("aos", 5000), ("soa", 5000)):
            configurations.append(dict(n=n, layout=layout, batch_size=batch, batches=max(100, 20000 // batch)))
    for n in range(2, 11):
        for backend, threads in (("serial", 1), ("openmp", 2), ("thrust", 2)):
            configurations.append(dict(backend=backend, threads=threads, n=n, batch_size=PARTICLES // n,
                                       batches=10 if backend == "thrust" else 100))
    configurations.append(dict(backend="thrust", threads=2, n=4, batch_size=PARTICLES // 4, batches=10,
                               histogram="atomic"))
    times = collections.defaultdict(list)
    for _ in range(repetitions):
        table = scratch / "timing.csv"
        table.unlink(missing_ok=True)
        for options in configurations:
            rambo("rambo_thrust" if options.get("backend") == "thrust" else "rambo", timing=table, **options)
        with open(table) as f:
            for row in csv.DictReader(f):
                batch, batches = int(row["batch_size"]), int(row["batches"])
                # the fastest batch, or the whole run if a batch is too short for the clock
                time_per_event = float(row["best_batch"]) / batch if batch >= 1000 else \
                    float(row["seconds"]) / batch / batches
                key = tuple(row[k] for k in ("backend", "threads", "layout", "histogram", "n", "batch_size", "task"))
                times[key].append(1e9 * time_per_event)
        write("timings.csv", ["backend", "threads", "layout", "histogram", "n", "batch_size", "task", "best_ns", "median_ns"],
              [[*key, f"{min(t):.4g}", f"{statistics.median(t):.4g}"] for key, t in times.items()])


if what in ("all", "events"):
    events()
if what in ("all", "timings"):
    timings()

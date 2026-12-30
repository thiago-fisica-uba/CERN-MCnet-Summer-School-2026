"""Durham jet resolutions, histograms and input/output in the YODA text format."""

import gzip
from math import log10, sqrt


def durham_scales(momenta):
    """Resolution scales y_{n,n+1} of the Durham algorithm (E scheme), starting with y_23."""
    p = [list(m) for m in momenta]
    e2 = sum(m[0] for m in p) ** 2

    def distance(a, b):
        c = (a[1] * b[1] + a[2] * b[2] + a[3] * b[3]) / sqrt(
            (a[1] * a[1] + a[2] * a[2] + a[3] * a[3]) * (b[1] * b[1] + b[2] * b[2] + b[3] * b[3]))
        return 2 * min(a[0], b[0]) ** 2 * (1 - min(1.0, max(-1.0, c))) / e2

    n = len(p)
    d = [[distance(p[i], p[j]) for j in range(i)] for i in range(n)]
    alive, scales = list(range(n)), []
    while len(alive) > 2:
        value, i, j = min((d[i][j], i, j) for k, i in enumerate(alive) for j in alive[:k])
        scales.append(value)
        p[j] = [a + b for a, b in zip(p[i], p[j])]
        alive.remove(i)
        for k in alive:
            if k != j:
                d[max(j, k)][min(j, k)] = distance(p[j], p[k])
    return scales[::-1]


class Histogram:
    """Weighted histogram with equal bins and the moments that YODA stores: sumw, sumw2, sumwx, sumwx2, entries."""

    def __init__(self, path, n, low, high):
        self.path, self.n, self.low, self.high = path, n, low, high
        self.bins = [[0.0] * 5 for _ in range(n + 2)]  # underflow, bins, overflow

    def fill(self, x, w=1.0, w2=None):
        i = 0 if x < self.low else min(self.n, int((x - self.low) / (self.high - self.low) * self.n)) + 1
        if x >= self.high:
            i = self.n + 1
        b = self.bins[i]
        b[0] += w
        b[1] += w * w if w2 is None else w2
        b[2] += w * x
        b[3] += w * x * x
        b[4] += 1

    def text(self, c):
        """YODA text with all the weights multiplied by c."""
        def moments(b):
            return "\t".join(f"{v:.6e}" for v in (c * b[0], c * c * b[1], c * b[2], c * b[3], b[4]))

        total = [sum(b[k] for b in self.bins) for k in range(5)]
        width = (self.high - self.low) / self.n
        lines = [f"BEGIN YODA_HISTO1D_V2 {self.path}", f"Path: {self.path}", "Title: ", "Type: Histo1D", "---",
                 "# ID\tID\tsumw\tsumw2\tsumwx\tsumwx2\tnumEntries", "Total\tTotal\t" + moments(total),
                 "Underflow\tUnderflow\t" + moments(self.bins[0]), "Overflow\tOverflow\t" + moments(self.bins[-1]),
                 "# xlow\txhigh\tsumw\tsumw2\tsumwx\tsumwx2\tnumEntries"]
        for i, b in enumerate(self.bins[1:-1]):
            lines.append(f"{self.low + i * width:.6e}\t{self.low + (i + 1) * width:.6e}\t" + moments(b))
        return "\n".join(lines + ["END YODA_HISTO1D_V2", ""])


class Counter:
    """Sum of weights, sum of squared weights and number of entries."""

    def __init__(self, path):
        self.path, self.sums = path, [0.0, 0.0, 0]

    def fill(self, w):
        self.sums[0] += w
        self.sums[1] += w * w
        self.sums[2] += 1

    def text(self, c):
        a, b, n = self.sums
        return "\n".join([f"BEGIN YODA_COUNTER_V2 {self.path}", f"Path: {self.path}", "Title: ", "Type: Counter", "---",
                          "# sumW\tsumW2\tnumEntries", f"{c * a:.8e}\t{c * c * b:.8e}\t{n}", "END YODA_COUNTER_V2", ""])


class JetRates:
    """Histograms of log10 y_{n,n+1} for n = 2 to 5, in pb, and control quantities of the shower.

    Each variation adds its own copy of the histograms. The histogram with [cov:...] in its name stores in the sumw2
    column the sum of w w', from which the covariance with the nominal prediction follows.
    """

    def __init__(self, variations=()):
        self.names = [""] + [f"[mur2={v:g}]" for v in variations]
        self.jets = [[self._jet_histogram(n, name) for n in range(2, 6)] for name in self.names]
        self.covariance = [[self._jet_histogram(n, f"[cov:mur2={v:g}]") for n in range(2, 6)] for v in variations]
        self.first = [Histogram("/Shower/log10_t_first" + name, 100, 0.0, 3.4) for name in self.names]
        self.shower_weight = [Counter("/Shower/weight" + name) for name in self.names]
        self.multiplicity = Histogram("/Shower/n_partons", 60, 0.5, 60.5)
        self.cross_section = {k: Counter(f"/Hard/cross_section{k}") for k in ("", "_S", "_H", "_H_positive", "_H_negative")}
        self.n = 0

    @staticmethod
    def _jet_histogram(n, name):
        return Histogram(f"/LL_JetRates/log10_y_{n}{n + 1}{name}", 100, -4.3, -0.3)

    def fill(self, hard, scales, weights):
        self.n += 1
        w = hard.weight
        self.cross_section[""].fill(w)
        self.cross_section["_" + hard.kind].fill(w)
        if hard.kind == "H" and w:
            self.cross_section["_H_positive" if w > 0 else "_H_negative"].fill(w)
        for v, counter, first in zip([1.0] + weights, self.shower_weight, self.first):
            counter.fill(v)
            if scales:
                first.fill(log10(scales[0]), v)
        self.multiplicity.fill(len(hard.partons), w)
        if w == 0:
            return
        for k, y in enumerate(durham_scales([p.p for p in hard.partons])[:4]):
            x = log10(y) if y > 0 else -99.0
            self.jets[0][k].fill(x, w)
            for i, v in enumerate(weights):
                self.jets[i + 1][k].fill(x, w * v)
                self.covariance[i][k].fill(x, 0.0, w * w * v)

    def write(self, filename):
        """Write everything normalized to the number of generated events."""
        c = 1 / self.n
        objects = [h for group in self.jets + self.covariance for h in group] + self.first + [self.multiplicity]
        text = "\n".join(o.text(c) for o in objects + self.shower_weight + list(self.cross_section.values()))
        with (gzip.open if filename.endswith(".gz") else open)(filename, "wt") as f:
            f.write(text)


def read_yoda(filename):
    """Read histograms and counters from a YODA text file (versions 1 and 2 of the format).

    Histograms are returned as {"edges": [...], "bins": [[sumw, sumw2, sumwx, sumwx2, entries], ...], "total": [...]} and
    counters as [sumw, sumw2, entries].
    """
    objects, path = {}, None
    with (gzip.open if str(filename).endswith(".gz") else open)(filename, "rt") as f:
        for line in f:
            words = line.replace("# BEGIN", "BEGIN").split()
            if words[:1] == ["BEGIN"]:
                path, counter = words[2], "COUNTER" in words[1]
                current = objects[path] = [] if counter else {"edges": [], "bins": [], "total": None}
            elif not words or path is None or line.startswith("#"):
                continue
            elif words[0].startswith("END"):
                path = None
            elif words[0] == "Total":
                current["total"] = [float(v) for v in words[2:]]
            elif words[0][0] in "-0123456789" and words[0] != "---":
                values = [float(v) for v in words]
                if counter:
                    current.extend(values)
                else:
                    current["edges"] += values[:2] if not current["edges"] else values[1:2]
                    current["bins"].append(values[2:])
    return objects

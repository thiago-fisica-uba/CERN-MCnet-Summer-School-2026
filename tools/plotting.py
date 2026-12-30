"""Figure style and weighted histograms with statistical uncertainties."""

import matplotlib.pyplot as plt
import numpy as np

COLORS = ["#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9", "#000000"]


def use_style():
    """Set the figure style used in every notebook."""
    plt.rcParams.update({
        "figure.figsize": (6.0, 4.2), "figure.dpi": 110, "savefig.dpi": 150,
        "figure.constrained_layout.use": True,
        "font.size": 11, "axes.labelsize": 12, "axes.titlesize": 11, "legend.fontsize": 9.5,
        "legend.frameon": False, "lines.linewidth": 1.5,
        "xtick.direction": "in", "ytick.direction": "in", "xtick.top": True, "ytick.right": True,
        "xtick.minor.visible": True, "ytick.minor.visible": True,
        "axes.prop_cycle": plt.cycler(color=COLORS),
    })


class Hist:
    """One-dimensional weighted histogram that stores the sum of squared weights."""

    def __init__(self, edges, label=""):
        self.edges = np.asarray(edges, dtype=float)
        self.label = label
        self.sumw = np.zeros(len(self.edges) - 1)
        self.sumw2 = np.zeros_like(self.sumw)
        self.total = 0.0  # sum of weights, including entries outside the range

    @classmethod
    def from_data(cls, x, edges, weights=None, label=""):
        return cls(edges, label).fill(x, weights)

    def fill(self, x, weights=None):
        x = np.atleast_1d(np.asarray(x, dtype=float))
        w = np.ones_like(x) if weights is None else np.broadcast_to(weights, x.shape).astype(float)
        self.sumw += np.histogram(x, self.edges, weights=w)[0]
        self.sumw2 += np.histogram(x, self.edges, weights=w**2)[0]
        self.total += w.sum()
        return self

    @property
    def centers(self):
        return 0.5 * (self.edges[1:] + self.edges[:-1])

    @property
    def widths(self):
        return np.diff(self.edges)

    def density(self, norm=None):
        """Return (1/norm) dN/dx and its uncertainty. The default norm is the total weight."""
        scale = 1.0 / ((self.total if norm is None else norm) * self.widths)
        return self.sumw * scale, np.sqrt(self.sumw2) * scale

    def draw(self, ax, norm=None, **style):
        """Draw the density as a step line with a band for the statistical uncertainty."""
        y, dy = self.density(norm)
        label = style.pop("label", self.label)
        line = ax.stairs(y, self.edges, label=label, lw=style.pop("lw", 1.5), **style)
        ax.fill_between(self.edges, np.append(y - dy, (y - dy)[-1]), np.append(y + dy, (y + dy)[-1]),
                        step="post", alpha=0.25, color=line.get_edgecolor(), lw=0)
        return line


def ratio(num, den, norm_num=None, norm_den=None):
    """Bin-by-bin ratio of two histograms with uncorrelated uncertainties."""
    (a, da), (b, db) = num.density(norm_num), den.density(norm_den)
    with np.errstate(divide="ignore", invalid="ignore"):
        r = np.where(b > 0, a / b, np.nan)
        dr = np.where((a > 0) & (b > 0), r * np.sqrt((da / a) ** 2 + (db / b) ** 2), np.nan)
    return r, dr


def ratio_axes(figsize=(6.0, 5.2)):
    """Return a figure with a main panel and a smaller ratio panel sharing the x axis."""
    fig, (top, low) = plt.subplots(2, 1, figsize=figsize, sharex=True, height_ratios=[3, 1])
    return fig, top, low


def draw_ratio(ax, num, den, norm_num=None, norm_den=None, color=None):
    r, dr = ratio(num, den, norm_num, norm_den)
    ax.stairs(r, num.edges, color=color, baseline=None)
    ax.errorbar(num.centers, r, dr, fmt="none", ecolor=color, elinewidth=1)


def chi2_test(observed, expected, variance=None):
    """Return chi2, degrees of freedom and p-value of a binned comparison."""
    from scipy.stats import chi2
    observed, expected = np.asarray(observed, float), np.asarray(expected, float)
    variance = expected if variance is None else np.asarray(variance, float)
    ok = variance > 0
    value = np.sum((observed[ok] - expected[ok]) ** 2 / variance[ok])
    return value, ok.sum(), chi2.sf(value, ok.sum())

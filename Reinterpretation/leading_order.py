"""Leading-order cross sections of neutral vector bosons in proton-proton collisions, with LHAPDF parton densities.

Every fermion is massless. A boson V couples to the chirality i of a fermion f with strength g_i^f.
"""

import lhapdf
import numpy as np

GEV2_TO_PB = 0.3893794e9  # (hbar c)^2 in pb GeV^2
CHARGE = {"u": 2 / 3, "d": -1 / 3, "e": -1.0, "v": 0.0}
ISOSPIN = {"u": 0.5, "d": -0.5, "e": -0.5, "v": 0.5}
NODES, WEIGHTS = np.polynomial.legendre.leggauss(80)


class Electroweak:
    """Tree-level parameters derived from 1/alpha, G_F and M_Z, as the UFO models do."""

    def __init__(self, inverse_alpha, fermi, mz, width_z):
        alpha = 1 / inverse_alpha
        self.mz, self.width_z = mz, width_z
        mw2 = mz**2 / 2 + np.sqrt(mz**4 / 4 - alpha * np.pi * mz**2 / (fermi * np.sqrt(2)))
        self.sw2 = 1 - mw2 / mz**2
        self.e = np.sqrt(4 * np.pi * alpha)

    def photon(self, f):
        return np.full(2, self.e * CHARGE[f])

    def z(self, f):
        """Left and right couplings of the Z boson, also those of a sequential Z'."""
        g = self.e / np.sqrt(self.sw2 * (1 - self.sw2))
        return g * np.array([ISOSPIN[f] - CHARGE[f] * self.sw2, -CHARGE[f] * self.sw2])


# parameters of the two UFO models
SM = Electroweak(132.507, 1.16639e-5, 91.188, 2.441404)
VPRIME = Electroweak(127.94, 1.17456e-5, 91.1876, 2.4952)


class Luminosity:
    """Quark-antiquark luminosity L_q(M^2) = (1/s) int dy [q(x1) qbar(x2) + qbar(x1) q(x2)] at a fixed scale."""

    def __init__(self, scale, pdf="NNPDF31_nnlo_as_0118_mc", s=13000.0**2):
        lhapdf.setVerbosity(0)
        self.pdf, self.q2, self.s = lhapdf.mkPDF(pdf, 0), scale**2, s

    def xf(self, flavor, x):
        return np.array([self.pdf.xfxQ2(flavor, xi, self.q2) for xi in x])

    def __call__(self, quark, m2):
        y = 0.5 * np.log(self.s / m2) * NODES
        x1, x2 = np.sqrt(m2 / self.s) * np.exp(y), np.sqrt(m2 / self.s) * np.exp(-y)
        pairs = self.xf(quark, x1) * self.xf(-quark, x2) + self.xf(-quark, x1) * self.xf(quark, x2)
        return 0.5 * np.log(self.s / m2) * np.sum(WEIGHTS * pairs) / m2


def partial_width(g, mass, colors=1):
    return colors * mass / (24 * np.pi) * np.sum(g**2)


def width_to_tops(g, mass, top):
    """V -> t tbar with the top mass."""
    left, right = g
    r = top**2 / mass**2
    return 3 * mass / (24 * np.pi) * np.sqrt(1 - 4 * r) * ((left**2 + right**2) * (1 - r) + 6 * r * left * right)


def total_width_sequential(ew, mass, top=173.3):
    """Width of a Z' with the couplings of the Z boson into the three families, without WW."""
    light = 3 * partial_width(ew.z("d"), mass, 3) + 2 * partial_width(ew.z("u"), mass, 3)
    return light + width_to_tops(ew.z("u"), mass, top) + 3 * (partial_width(ew.z("e"), mass) + partial_width(ew.z("v"), mass))


def sigma_on_shell(coupling, mass, lumi, quarks):
    """p p > V at zero width: sigma-hat = pi (gL^2 + gR^2) / 6 delta(shat - M^2)."""
    total = sum(np.pi / 6 * np.sum(coupling("d" if q % 2 else "u") ** 2) * lumi(q, mass**2) for q in quarks)
    return GEV2_TO_PB * total


def sigma_dilepton(bosons, lumi, quarks, m_low, m_high, n=60):
    """p p > l+ l- between two masses. `bosons` is a list of (coupling function, mass, width)."""
    # the mapping M^2 = M0^2 + M0 Gamma tan(t) flattens the narrowest resonance
    resonances = [(m, w) for _, m, w in bosons if w > 0]
    m0, w0 = resonances[0]
    t_low, t_high = (np.arctan((m**2 - m0**2) / (m0 * w0)) for m in (m_low, m_high))
    pieces = np.linspace(t_low, t_high, 5)
    x, wx = np.polynomial.legendre.leggauss(n)
    total = 0.0
    for a, b in zip(pieces, pieces[1:]):
        for t, w in zip(0.5 * (a + b) + 0.5 * (b - a) * x, 0.5 * (b - a) * wx):
            shat = m0**2 + m0 * w0 * np.tan(t)
            jacobian = m0 * w0 / np.cos(t) ** 2
            for q in quarks:
                f = "d" if q % 2 else "u"
                amplitude = sum(np.outer(g(f), g("e")) / (shat - m**2 + 1j * m * width) for g, m, width in bosons)
                partonic = shat / (48 * np.pi) * np.sum(np.abs(amplitude) ** 2) / 3
                total += w * jacobian * partonic * lumi(q, shat)
    return GEV2_TO_PB * total

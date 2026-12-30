"""Running coupling and dipole splitting functions, eq. (3.22) of arXiv:1411.4085."""

from math import log, pi

NC = 3.0
CA, CF, TR = NC, (NC**2 - 1) / (2 * NC), 0.5


class AlphaS:
    """Strong coupling at one or two loops with flavor thresholds, or a constant if loops = 0."""

    def __init__(self, alpha_mz=0.118, mz=91.1876, mb=4.75, mc=1.3, loops=2):
        self.loops, self.alpha_mz = loops, alpha_mz
        self.regions = [(mb**2, 5, mz**2, alpha_mz)]  # lower edge, flavors, reference scale, reference value
        self.regions.append((mc**2, 4, mb**2, self(mb**2)))
        self.regions.append((0.0, 3, mc**2, self(mc**2)))

    def __call__(self, t):
        if self.loops == 0:
            return self.alpha_mz
        for edge, nf, t_ref, a_ref in self.regions:
            if t >= edge:
                break
        b0 = (11 * CA - 4 * TR * nf) / (12 * pi)
        w = 1 + b0 * a_ref * log(t / t_ref)
        if self.loops == 1:
            return a_ref / w
        b1 = (17 * CA**2 - (10 * CA + 6 * CF) * TR * nf) / (24 * pi**2)
        return a_ref / w * (1 - b1 / b0 * a_ref * log(w) / w)


class Pqq:
    """q -> q g, where z is the momentum fraction of the quark."""

    @staticmethod
    def value(z, y):
        return CF * (2 / (1 - z * (1 - y)) - (1 + z))

    @staticmethod
    def bound(z):
        return 2 * CF / (1 - z)

    @staticmethod
    def integral(lo, hi):
        """Integral of the bound between lo and hi."""
        return 2 * CF * log((1 - lo) / (1 - hi))

    @staticmethod
    def sample(lo, hi, r):
        """Value of z distributed as the bound, from a uniform number r."""
        return 1 - (1 - lo) * ((1 - hi) / (1 - lo)) ** r


class Pgg:
    """g -> g g. A gluon belongs to two dipoles and each one carries half of the splitting function."""

    sample = Pqq.sample

    @staticmethod
    def value(z, y):
        return CA / 2 * (2 / (1 - z * (1 - y)) - 2 + z * (1 - z))

    @staticmethod
    def bound(z):
        return CA / (1 - z)

    @staticmethod
    def integral(lo, hi):
        return CA * log((1 - lo) / (1 - hi))


class Pgq:
    """g -> q qbar for one flavor, also divided between two dipoles."""

    @staticmethod
    def value(z, y):
        return TR / 2 * (1 - 2 * z * (1 - z))

    @staticmethod
    def bound(z):
        return TR / 2

    @staticmethod
    def integral(lo, hi):
        return TR / 2 * (hi - lo)

    @staticmethod
    def sample(lo, hi, r):
        return lo + (hi - lo) * r


def real_over_born(y13, y23):
    """|M(q qbar g)|^2 / |M(q qbar)|^2 for a virtual photon, in units of 8 pi alpha_s C_F / Q^2.

    The arguments are y_ij = 2 p_i p_j / Q^2, with 1 = quark, 2 = antiquark, 3 = gluon.
    """
    return ((1 - y13) ** 2 + (1 - y23) ** 2) / (y13 * y23)


def dipole(y_emission, y_other):
    """Catani-Seymour dipole in the same units. The emitter and the gluon have invariant y_emission."""
    z = 1 - y_other / (1 - y_emission)
    return Pqq.value(z, y_emission) / (CF * y_emission)


def me_correction(z, y):
    """Matrix element for gamma* -> q qbar g over the sum of the two dipoles, at the point (z, y) of either of them."""
    other = (1 - z) * (1 - y)
    return real_over_born(y, other) / (dipole(y, other) + dipole(other, y))

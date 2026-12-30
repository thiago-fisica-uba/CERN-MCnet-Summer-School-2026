"""Hard process e+ e- -> gamma*/Z -> q qbar at leading order, and at NLO for POWHEG and MC@NLO.

The Born configurations are unweighted, so at leading order every event carries the total cross section in pb.
"""

from math import cos, log, pi, sin, sqrt

from event import HardEvent, Parton
from kinematics import dipole_variables, dot, split_momenta
from qcd import CF, dipole, real_over_born

GEV2_TO_PB = 3.89379656e8
Y_MIN = 1e-10  # points closer to the singular limits are skipped, where the subtraction would lose all its digits


class NLOCoefficients:
    """Laurent coefficients (1/eps^2, 1/eps, finite part) in units of alpha_s C_F / (2 pi), with L = log(mu^2 / s)."""

    @staticmethod
    def virtual(L):
        return -2.0, -3.0 - 2 * L, -8 + pi**2 - 3 * L - L**2

    @staticmethod
    def real(L):
        return 2.0, 3.0 + 2 * L, 19 / 2 - pi**2 + 3 * L + L**2

    @staticmethod
    def dipoles(L):
        """Sum of the two integrated Catani-Seymour dipoles."""
        return 2.0, 3.0 + 2 * L, 10 - pi**2 + 3 * L + L**2


class QuarkPairProduction:
    MZ, GAMMA_Z = 91.1876, 2.4952
    ALPHA, SIN2 = 1 / 128.802, 0.22293
    FLAVORS = (1, 2, 3, 4, 5)

    def __init__(self, alpha_s, energy=91.2, rng=None, h_fraction=0.25, mu2=None, soft_exponent=0.5):
        self.alpha_s, self.energy, self.s = alpha_s, energy, energy**2
        self.rng, self.h_fraction = rng, h_fraction
        self.soft_exponent = soft_exponent  # H events are sampled with density (1 - z)^(-soft_exponent)
        self.mu2 = self.s if mu2 is None else mu2
        self.coupling = {f: self._angular_coefficients(f) for f in self.FLAVORS}
        self.bound = max(2 * a + abs(b) for a, b in self.coupling.values())
        # integral of a (1 + c^2) + b c over the solid angle, with the flux factor and the average over c
        self.sigma_flavor = {f: GEV2_TO_PB * a * 4 / 3 / (16 * pi * self.s) for f, (a, _) in self.coupling.items()}
        self.sigma_lo = sum(self.sigma_flavor.values())

    def _angular_coefficients(self, flavor):
        """a and b in |M|^2 = a (1 + cos^2) + b cos, averaged over the lepton spins and summed over quark colors."""
        qe, ae = -1.0, -0.5
        qf, af = (2 / 3, 0.5) if flavor in (2, 4) else (-1 / 3, -0.5)
        ve, vf = ae - 2 * qe * self.SIN2, af - 2 * qf * self.SIN2
        kappa = self.s / (4 * self.SIN2 * (1 - self.SIN2))
        detuning = self.s - self.MZ**2
        propagator = detuning**2 + (self.MZ * self.GAMMA_Z) ** 2
        interference, resonance = kappa * detuning / propagator, kappa**2 / propagator
        norm = 3 * (4 * pi * self.ALPHA) ** 2
        a = (qe * qf) ** 2 + 2 * qe * qf * ve * vf * interference + (ae**2 + ve**2) * (af**2 + vf**2) * resonance
        b = 4 * qe * qf * ae * af * interference + 8 * ae * ve * af * vf * resonance
        return norm * a, norm * b

    def born(self, flavor, cos_theta):
        """Squared matrix element as a function of the angle between the electron and the quark."""
        a, b = self.coupling[flavor]
        return a * (1 + cos_theta**2) + b * cos_theta

    def _born_configuration(self):
        random = self.rng.random
        while True:
            flavor, c = self.FLAVORS[int(5 * random())], 2 * random() - 1
            if self.bound * random() < self.born(flavor, c):
                break
        phi, e, s = 2 * pi * random(), self.energy / 2, sqrt(1 - c * c)
        x, y, z = e * s * cos(phi), e * s * sin(phi), e * c
        return flavor, (e, x, y, z), (e, -x, -y, -z), self.born(flavor, c)

    def _nlo_factor(self, emission):
        """1 + alpha_s C_F / (2 pi) (V + I). Raises an error if the poles do not cancel."""
        L = log(self.mu2 / self.s)
        poles = [v + r for v, r in zip(NLOCoefficients.virtual(L), emission(L))]
        if abs(poles[0]) > 1e-12 or abs(poles[1]) > 1e-12:
            raise ArithmeticError("the infrared poles do not cancel")
        return 1 + self.alpha_s(self.mu2) * CF / (2 * pi) * poles[2]

    def _pair_event(self, weight):
        flavor, p1, p2, _ = self._born_configuration()
        return HardEvent([Parton(flavor, p1, 1, 0), Parton(-flavor, p2, 0, 1)], weight, self.s)

    def lo_event(self):
        return self._pair_event(self.sigma_lo)

    def powheg_event(self):
        """Born configuration with the weight B + V + integral of R."""
        return self._pair_event(self.sigma_lo * self._nlo_factor(NLOCoefficients.real))

    def s_event(self):
        """Standard event of MC@NLO, with the weight B + V + integral of the dipoles."""
        return self._pair_event(self.sigma_lo * self._nlo_factor(NLOCoefficients.dipoles))

    def subtraction_terms(self, flavor, p1, p2, p3):
        """Dipoles with the quark and with the antiquark as emitter, each with its own underlying Born configuration."""
        s12, s13, s23 = 2 * dot(p1, p2), 2 * dot(p1, p3), 2 * dot(p2, p3)
        total = s12 + s13 + s23
        y13, y23 = s13 / total, s23 / total
        # In the dipole (13, 2) the Born pair is back to back along p2, in the dipole (23, 1) along p1.
        return (dipole(y13, y23) * self.born(flavor, -p2[3] / p2[0]), dipole(y23, y13) * self.born(flavor, p1[3] / p1[0]))

    def h_event(self):
        """Hard event of MC@NLO: three partons with the weight R - D1 - D2 and the scale of the likelier history."""
        random = self.rng.random
        flavor, p1, p2, born = self._born_configuration()
        a = self.soft_exponent
        y, z, phi = random() ** 2, 1 - random() ** (1 / (1 - a)), 2 * pi * random()
        jacobian = 2 * sqrt(y) * (1 - y) * (1 - z) ** a / (1 - a)
        if random() < 0.5:
            q, g, qbar = split_momenta(z, y, phi, p1, p2)
        else:
            qbar, g, q = split_momenta(z, y, phi, p2, p1)
        _, y13, _ = dipole_variables(q, g, qbar)
        _, y23, _ = dipole_variables(qbar, g, q)
        if min(y13, y23) < Y_MIN:
            return HardEvent([Parton(flavor, p1, 1, 0), Parton(-flavor, p2, 0, 1)], 0.0, 0.0, kind="H")
        d1, d2 = self.subtraction_terms(flavor, q, qbar, g)
        weight = self.alpha_s(self.mu2) * CF / (2 * pi) * jacobian * (born * real_over_born(y13, y23) - d1 - d2) / born
        z, y, _ = dipole_variables(q, g, qbar) if random() * (d1 + d2) < d1 else dipole_variables(qbar, g, q)
        partons = [Parton(flavor, q, 1, 0), Parton(-flavor, qbar, 0, 2), Parton(21, g, 2, 1)]
        return HardEvent(partons, self.sigma_lo * weight, self.s * y * z * (1 - z), last_color=2, kind="H")

    def mcatnlo_event(self):
        """Choose an S or an H event and divide the weight by the probability of the choice."""
        if self.rng.random() < self.h_fraction:
            event, probability = self.h_event(), self.h_fraction
        else:
            event, probability = self.s_event(), 1 - self.h_fraction
        event.weight /= probability
        return event

"""Final-state dipole shower ordered in transverse momentum, with scale variations and a matrix-element correction."""

from math import pi, sqrt

from event import Parton
from kinematics import dot, split_momenta
from qcd import Pgg, Pgq, Pqq, me_correction


def split_colors(flavors, emitter, spectator, new, r):
    """Colors (color, anticolor) of the two daughters in the leading-color approximation."""
    c, a = emitter.color, emitter.anticolor
    mother, first, _ = flavors
    if mother != 21:
        return ((new, 0), (c, new)) if mother > 0 else ((0, new), (new, a))
    if first != 21:
        return ((c, 0), (0, a)) if first > 0 else ((0, a), (c, 0))
    # g -> g g: the second daughter, soft when z -> 1, is emitted between the emitter and the spectator
    by_color, by_anticolor = c == spectator.anticolor, a == spectator.color
    if by_color and not (by_anticolor and r > 0.5):
        return (new, a), (c, new)
    return (c, new), (new, a)


class Shower:
    """Veto algorithm in t = s_dip y z (1 - z).

    mur2        factor that multiplies the argument of the coupling, alpha_s(mur2 * t)
    variations  further factors, relative to mur2, for which weights are computed on the fly (self.weights)
    corrected   apply the matrix-element correction to the first emission of a q qbar pair
    headroom    factor >= 1 that raises the overestimate of the coupling: slower, but with smoother weights
    """

    def __init__(self, alpha_s, t0=1.0, rng=None, mur2=1.0, variations=(), corrected=False, headroom=1.0, flavors=5):
        self.alpha_s, self.t0, self.rng = alpha_s, t0, rng
        self.mur2, self.variations, self.corrected = mur2, tuple(variations), corrected
        self.alpha_max = headroom * alpha_s(mur2 * t0)
        self.quark = [(Pqq, None)]
        self.gluon = [(Pgg, (21, 21, 21))] + [(Pgq, (21, q, -q)) for q in range(1, flavors + 1)]
        self.weights, self.last_color = [1.0] * len(self.variations), 1

    def dipoles(self, partons):
        """Color-connected pairs that can radiate above the cutoff, with the range of z and the overestimated rate."""
        found = []
        for emitter in partons:
            kernels = self.gluon if emitter.pid == 21 else self.quark
            for spectator in partons:
                if spectator is emitter or not emitter.connected(spectator):
                    continue
                s_dip = 2 * dot(emitter.p, spectator.p)
                if s_dip <= 4 * self.t0:
                    continue
                hi = 0.5 * (1 + sqrt(1 - 4 * self.t0 / s_dip))
                rate = 0.0
                for kernel, _ in kernels:
                    rate += kernel.integral(1 - hi, hi)
                found.append((emitter, spectator, s_dip, hi, kernels, rate))
        return found

    def trial_emission(self, dipoles, t):
        """Highest of the trial scales of all the dipoles, or None as the winner if they are all below the cutoff."""
        best, winner = self.t0, None
        for dipole in dipoles:
            trial = t * self.rng.random() ** (2 * pi / (self.alpha_max * dipole[5]))
            if trial > best:
                best, winner = trial, dipole
        return best, winner

    def next_emission(self, partons, t):
        """Evolve down from the scale t. Return the scale of the emission, or None if the cutoff is reached first."""
        random = self.rng.random
        correct = self.corrected and len(partons) == 2
        dipoles = self.dipoles(partons)
        while True:
            t, winner = self.trial_emission(dipoles, t)
            if winner is None:
                return None
            emitter, spectator, s_dip, hi, kernels, rate = winner
            pick = random() * rate
            for kernel, flavors in kernels:
                pick -= kernel.integral(1 - hi, hi)
                if pick <= 0:
                    break
            z = kernel.sample(1 - hi, hi, random())
            y = t / (s_dip * z * (1 - z))
            if y >= 1:  # the range of z was computed for the cutoff, which is wider than the one at t
                continue
            alpha = self.alpha_s(self.mur2 * t)
            accept = (1 - y) * alpha * kernel.value(z, y) / (self.alpha_max * kernel.bound(z))
            if correct:
                accept *= me_correction(z, y)
            accepted = random() < accept
            self.reweight(t, alpha, accept, accepted)
            if accepted:
                self.branch(partons, emitter, spectator, flavors or (emitter.pid, emitter.pid, 21), z, y)
                return t

    def reweight(self, t, alpha, accept, accepted):
        """Multiply the weights by f'/f for an accepted trial and by (g - f')/(g - f) for a rejected one."""
        for i, factor in enumerate(self.variations):
            ratio = self.alpha_s(self.mur2 * factor * t) / alpha
            self.weights[i] *= ratio if accepted else (1 - ratio * accept) / (1 - accept)

    def branch(self, partons, emitter, spectator, flavors, z, y):
        self.last_color += 1
        p_i, p_j, p_k = split_momenta(z, y, 2 * pi * self.rng.random(), emitter.p, spectator.p)
        first, second = split_colors(flavors, emitter, spectator, self.last_color, self.rng.random())
        partons.append(Parton(flavors[2], p_j, *second))
        emitter.pid, emitter.p, (emitter.color, emitter.anticolor) = flavors[1], p_i, first
        spectator.p = p_k

    def run(self, partons, t_start, last_color):
        """Shower the partons in place and return the list of emission scales.

        last_color is the highest color index in use: 1 for q qbar and 2 for q qbar g.
        """
        self.last_color = last_color
        self.weights = [1.0] * len(self.variations)
        scales, t = [], t_start
        while True:
            t = self.next_emission(partons, t)
            if t is None:
                return scales
            scales.append(t)

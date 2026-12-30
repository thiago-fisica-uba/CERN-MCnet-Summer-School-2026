"""Partons, hard events and conservation checks."""

from kinematics import dot


class Parton:
    __slots__ = ("pid", "p", "color", "anticolor")

    def __init__(self, pid, p, color=0, anticolor=0):
        self.pid, self.p, self.color, self.anticolor = pid, p, color, anticolor

    def connected(self, other):
        return (self.color > 0 and self.color == other.anticolor) or \
               (self.anticolor > 0 and self.anticolor == other.color)

    def __repr__(self):
        return f"Parton({self.pid}, {self.p}, {self.color}, {self.anticolor})"


class HardEvent:
    """Partons of the hard process with the weight in pb and what the shower needs to continue the event."""

    __slots__ = ("partons", "weight", "t_start", "last_color", "kind")

    def __init__(self, partons, weight, t_start, last_color=1, kind="S"):
        self.partons, self.weight, self.t_start = partons, weight, t_start
        self.last_color, self.kind = last_color, kind


def colors_are_consistent(partons):
    """Every color index has to appear exactly once as a color and exactly once as an anticolor.

    Counting the net flow of each index is not enough: it does not notice an index that was assigned twice.
    """
    colors = sorted(p.color for p in partons if p.color)
    anticolors = sorted(p.anticolor for p in partons if p.anticolor)
    return colors == anticolors and len(set(colors)) == len(colors)


def check_event(partons, energy, tolerance=1e-9):
    """Verify momentum conservation in the center-of-mass frame, massless partons and color flow."""
    total = (energy, 0.0, 0.0, 0.0)
    momentum = all(abs(sum(p.p[i] for p in partons) - total[i]) < tolerance * energy for i in range(4))
    massless = all(abs(dot(p.p, p.p)) < tolerance * energy**2 for p in partons)
    return momentum and massless and colors_are_consistent(partons)

"""Core checks of the shower. Run with `pytest -q` or `python test_shower.py` (standard library only)."""

import os
import random
import tempfile
from math import exp, isclose, log, pi, sqrt

from analysis import Histogram, durham_scales, read_yoda
from event import Parton, check_event, colors_are_consistent
from hard_process import NLOCoefficients, QuarkPairProduction
from kinematics import add, dipole_variables, dot, split_momenta
from qcd import CA, CF, TR, AlphaS, Pgg, Pgq, Pqq, dipole, me_correction, real_over_born
from shower import Shower, split_colors

ENERGY = 91.2


def light_like(rng):
    v = [rng.gauss(0, 1) for _ in range(3)]
    e, r = 50 * rng.random(), sqrt(sum(x * x for x in v))
    return (e, *(e * x / r for x in v))


def generator(mode="lo_event", seed=1, **options):
    rng, alpha_s = random.Random(seed), AlphaS()
    process = QuarkPairProduction(alpha_s, ENERGY, rng)
    return getattr(process, mode), Shower(alpha_s, rng=rng, **options), process


def test_alpha_s():
    alpha_s = AlphaS(0.118)
    assert isclose(alpha_s(91.1876**2), 0.118)
    for m in (4.75, 1.3):
        assert isclose(alpha_s(m**2 * (1 - 1e-12)), alpha_s(m**2 * (1 + 1e-12)), rel_tol=1e-9)


def test_kinematics():
    rng = random.Random(2)
    for _ in range(2000):
        a, b, z, y = light_like(rng), light_like(rng), rng.uniform(0.01, 0.99), 10 ** rng.uniform(-4, -0.05)
        i, j, k = split_momenta(z, y, 2 * pi * rng.random(), a, b)
        e = a[0] + b[0]
        assert all(abs(u - v) < 1e-9 * e for u, v in zip(add(add(i, j), k), add(a, b)))
        assert all(abs(dot(v, v)) < 1e-9 * e * e for v in (i, j, k))
        z1, y1, s = dipole_variables(i, j, k)
        assert isclose(z1, z, rel_tol=1e-6) and isclose(y1, y, rel_tol=1e-6) and isclose(s, 2 * dot(a, b), rel_tol=1e-6)


def test_kernels():
    grid = [(i + 0.5) / 100 for i in range(100)]
    for kernel in (Pqq, Pgg, Pgq):
        assert all(0 <= kernel.value(z, y) <= kernel.bound(z) for z in grid for y in grid)
        assert isclose(sum(kernel.bound(0.1 + 0.8 * z) for z in grid) * 0.008, kernel.integral(0.1, 0.9), rel_tol=1e-3)
    for z in grid:  # two dipoles add up to the Altarelli-Parisi functions in the collinear limit
        assert isclose(Pqq.value(z, 0), CF * (1 + z * z) / (1 - z))
        assert isclose(Pgg.value(z, 0) + Pgg.value(1 - z, 0), CA * (z / (1 - z) + (1 - z) / z + z * (1 - z)))
        assert isclose(2 * Pgq.value(z, 0), TR * (z * z + (1 - z) ** 2))


def test_colors():
    spectators = [Parton(-1, None, 0, 1), Parton(1, None, 2, 0), Parton(21, None, 2, 1)]
    for spectator in spectators:
        for flavors in ((21, 21, 21), (21, 1, -1)):
            for r in (0.2, 0.8):
                first, second = split_colors(flavors, Parton(21, None, 1, 2), spectator, 9, r)
                assert sorted([first[0], second[0]]) in ([0, 1], [1, 9]) and sorted([first[1], second[1]]) in ([0, 2], [2, 9])
    assert split_colors((1, 1, 21), Parton(1, None, 1, 0), spectators[0], 9, 0) == ((9, 0), (1, 9))
    assert split_colors((-1, -1, 21), Parton(-1, None, 0, 1), spectators[1], 9, 0) == ((0, 9), (9, 1))


def test_me_correction():
    """The correction is R / (D1 + D2), between 0 and 1, and R - D1 - D2 has a simple closed form."""
    rng = random.Random(3)
    for _ in range(5000):
        y, z = rng.random(), rng.random()
        x = (1 - z) * (1 - y)
        worksheet = (1 - x) * ((1 - x)**2 + (x / (1 - z))**2) / (1 - x * (1 + z) + x * x * (z + (z / (1 - z))**2))
        assert isclose(me_correction(z, y), worksheet, rel_tol=1e-9) and 0 < worksheet <= 1
        difference = -x / (1 - y) - y / (1 - x)
        assert abs(real_over_born(y, x) - dipole(y, x) - dipole(x, y) - difference) < 1e-9 / (x * y)


def test_poles_cancel():
    for L in (-1.4, 0.0, 1.4):
        for emission in (NLOCoefficients.real, NLOCoefficients.dipoles):
            assert all(abs(v + r) < 1e-12 for v, r in zip(NLOCoefficients.virtual(L)[:2], emission(L)[:2]))
    assert isclose(NLOCoefficients.virtual(0)[2] + NLOCoefficients.real(0)[2], 1.5)


def test_durham():
    x1, x2 = 0.9, 0.8  # three partons: E_i = x_i Q / 2 and s_12 = 1 - x_3
    x3 = 2 - x1 - x2
    c = 1 - 2 * (1 - x3) / (x1 * x2)
    d = 1 - 2 * (1 - x2) / (x1 * x3)
    p = [(x1, x1, 0, 0), (x2, x2 * c, x2 * sqrt(1 - c * c), 0), (x3, x3 * d, -x3 * sqrt(1 - d * d), 0)]
    expected = min(min(a / b, b / a) * (1 - e) for a, b, e in ((x1, x2, x3), (x1, x3, x2), (x2, x3, x1)))
    assert isclose(durham_scales(p)[0], expected, rel_tol=1e-9)


def test_sudakov():
    """Probability of no emission above the cutoff, from the veto algorithm and from a midpoint integral."""
    alpha_s, s, t0, n = AlphaS(), ENERGY**2, 1.0, 200
    exponent, width = 0.0, log(s / 4 / t0) / n
    for i in range(n):
        t = t0 * exp((i + 0.5) * width)
        root = sqrt(1 - 4 * t / s)
        for j in range(n):  # uniform in u = log(z / (1 - z))
            top = log((1 + root) / (1 - root))
            u = -top + (j + 0.5) * 2 * top / n
            z = 1 / (1 + exp(-u))
            y = t / (s * z * (1 - z))
            exponent += 2 * alpha_s(t) / (2 * pi) * (1 - y) * Pqq.value(z, y) * z * (1 - z) * width * 2 * top / n
    make, shower, _ = generator()
    events = 4000
    none = sum(shower.next_emission(make().partons, s) is None for _ in range(events))
    p = exp(-exponent)
    assert abs(none / events - p) < 4 * sqrt(p * (1 - p) / events)


def test_events_conserve_everything():
    for mode in ("lo_event", "mcatnlo_event"):
        make, shower, _ = generator(mode, seed=5)
        for _ in range(300):
            hard = make()
            shower.run(hard.partons, hard.t_start, hard.last_color)
            assert check_event(hard.partons, ENERGY)


def test_color_index_of_hard_events():
    """With the counter reset to 1, the second color line of a q qbar g event is assigned twice."""
    make, shower, _ = generator("h_event", seed=6)
    broken = 0
    for _ in range(300):
        hard = make()
        emissions = shower.run(hard.partons, hard.t_start, 1)
        broken += not colors_are_consistent(hard.partons) and len(emissions) > 0
    assert broken > 0


def test_weights_are_unitary():
    """The scale variation changes the shape but not the cross section: the mean weight is 1."""
    make, shower, _ = generator(seed=7, variations=(2.0,))
    weights = []
    for _ in range(2000):
        hard = make()
        shower.run(hard.partons, hard.t_start, hard.last_color)
        weights += shower.weights
    mean = sum(weights) / len(weights)
    error = sqrt(sum((w - mean) ** 2 for w in weights)) / len(weights)
    assert abs(mean - 1) < 4 * error


def test_nlo_cross_section():
    make, _, process = generator("mcatnlo_event", seed=8)
    weights = [make().weight for _ in range(40000)]
    mean = sum(weights) / len(weights)
    error = sqrt(sum((w - mean) ** 2 for w in weights)) / len(weights)
    nlo = process.sigma_lo * (1 + process.alpha_s(ENERGY**2) / pi)
    assert isclose(process.powheg_event().weight, nlo) and abs(mean - nlo) < 4 * error


def test_yoda_round_trip():
    h = Histogram("/test/x", 4, 0.0, 2.0)
    for x, w in ((-1, 1.0), (0.1, 2.0), (1.9, -0.5), (2.5, 1.0)):
        h.fill(x, w)
    with tempfile.TemporaryDirectory() as folder:
        name = os.path.join(folder, "h.yoda")
        with open(name, "w") as f:
            f.write(h.text(1.0))
        data = read_yoda(name)["/test/x"]
    assert data["edges"] == [0.0, 0.5, 1.0, 1.5, 2.0]
    assert [b[0] for b in data["bins"]] == [2.0, 0.0, 0.0, -0.5] and data["total"][0] == 3.5


if __name__ == "__main__":
    for name, test in list(globals().items()):
        if name.startswith("test_"):
            test()
            print("passed", name)

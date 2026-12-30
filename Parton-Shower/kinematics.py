"""Four-vectors and dipole kinematics for massless partons.

Four-vectors are tuples (E, px, py, pz) with the metric (+,-,-,-), which is faster than arrays for single particles.
"""

from math import cos, sin, sqrt


def dot(a, b):
    return a[0] * b[0] - a[1] * b[1] - a[2] * b[2] - a[3] * b[3]


def add(a, b):
    return (a[0] + b[0], a[1] + b[1], a[2] + b[2], a[3] + b[3])


def scale(c, a):
    return (c * a[0], c * a[1], c * a[2], c * a[3])


def combine3(c1, a, c2, b, c3, d):
    """Linear combination c1 a + c2 b + c3 d."""
    return (c1 * a[0] + c2 * b[0] + c3 * d[0], c1 * a[1] + c2 * b[1] + c3 * d[1],
            c1 * a[2] + c2 * b[2] + c3 * d[2], c1 * a[3] + c2 * b[3] + c3 * d[3])


AXES = ((0.0, 1.0, 0.0, 0.0), (0.0, 0.0, 1.0, 0.0), (0.0, 0.0, 0.0, 1.0))


def transverse_basis(a, b):
    """Two orthonormal space-like vectors orthogonal to the light-like vectors a and b, in any frame.

    The first one is a coordinate axis with its components along a and b projected out. The axis is the one that is
    least aligned with the dipole, so the construction also works when a and b are back to back. The second one is the
    contraction of the Levi-Civita tensor with a, b and the first vector.
    """
    d = dot(a, b)
    best, size = None, -1.0
    for axis in AXES:
        ea, eb = dot(axis, a), dot(axis, b)
        norm = 1 + 2 * ea * eb / d  # minus the squared norm of the projected axis
        if norm > size:
            best, size = (axis, ea, eb), norm
    axis, ea, eb = best
    n1 = scale(1 / sqrt(size), combine3(1.0, axis, -eb / d, a, -ea / d, b))
    m01, m02, m03 = a[0] * b[1] - a[1] * b[0], a[0] * b[2] - a[2] * b[0], a[0] * b[3] - a[3] * b[0]
    m12, m13, m23 = a[1] * b[2] - a[2] * b[1], a[1] * b[3] - a[3] * b[1], a[2] * b[3] - a[3] * b[2]
    n2 = ((n1[1] * m23 - n1[2] * m13 + n1[3] * m12) / d, (n1[0] * m23 - n1[2] * m03 + n1[3] * m02) / d,
          -(n1[0] * m13 - n1[1] * m03 + n1[3] * m01) / d, (n1[0] * m12 - n1[1] * m02 + n1[2] * m01) / d)
    return n1, n2


def split_momenta(z, y, phi, pij, pk):
    """Momenta after the branching (ij) + k -> i + j + k. Momentum is conserved and all the partons stay massless."""
    n1, n2 = transverse_basis(pij, pk)
    kt = sqrt(2 * dot(pij, pk) * y * z * (1 - z))
    k1, k2 = kt * cos(phi), kt * sin(phi)
    kperp = (k1 * n1[0] + k2 * n2[0], k1 * n1[1] + k2 * n2[1], k1 * n1[2] + k2 * n2[2], k1 * n1[3] + k2 * n2[3])
    return (combine3(z, pij, (1 - z) * y, pk, 1.0, kperp), combine3(1 - z, pij, z * y, pk, -1.0, kperp),
            scale(1 - y, pk))


def dipole_variables(pi, pj, pk):
    """Inverse of split_momenta: z, y and the squared mass of the dipole."""
    ij, ik, jk = dot(pi, pj), dot(pi, pk), dot(pj, pk)
    return ik / (ik + jk), ij / (ij + ik + jk), 2 * (ij + ik + jk)

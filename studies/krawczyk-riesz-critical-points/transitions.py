"""Track the same analytic equilibria across changes in inertia. See transitions.md."""

from fractions import Fraction as Q
from math import isqrt

from verify import certify


SCALE = 1 << 100
RADIUS = Q(1, 1 << 68)


def root_lo(q):
    """0 <= sqrt(q) - root_lo(q) < 1/SCALE."""
    return Q(isqrt((q * SCALE**2) // 1), SCALE)


def simplex(m):
    """Lower triangular factor of the regular simplex Gram matrix."""
    diagonal = [root_lo(Q((m + 1) * (m - j), m * (m - j + 1))) for j in range(m)]
    return [
        [x if i == j else -x / (m - j) for j, x in enumerate(diagonal[:i + 1])]
        for i in range(m + 1)
    ]


def pentagon():
    """Equatorial vertices at angles 0, ±72, ±144 degrees."""
    points = [[Q(1)]]
    for k in (1, -1):
        # cos(theta) = (k sqrt(5)-1)/4, sin(theta) = sqrt(10+2k sqrt(5))/4.
        # The inner radicand exceeds 4, so sqrt is Lipschitz here with constant 1/4.
        t = k * root_lo(Q(5))
        x, y = (t - 1) / 4, root_lo(10 + 2 * t) / 4
        points.extend([[x, y], [x, -y]])
    return points


def even_polygons():
    """Double a triangle, a semicircle of the octagon and a pentagon by antipodes."""
    q = root_lo(Q(1, 2))
    for half in (simplex(2), [[Q(1)], [q, q], [Q(0), Q(1)], [-q, q]], pentagon()):
        yield half + [[-row[0], -row[-1] if len(row) == 2 else Q(0)] for row in half]


def branch(d, equator):
    # Pole, equator, antipode. All equatorial u are the transverse Cartesian
    # components themselves. Their rounding error is at most two grid steps.
    if 2 >= SCALE * RADIUS:
        raise ValueError("invalid transition box")
    signs = [1] * (1 + len(equator)) + [-1]
    center = [x for row in equator for x in row] + [Q(0)] * (d - 1)
    return signs, center, RADIUS


def crossing(d, equator, lo, hi, expected):
    if not 0 < lo < hi:
        raise ValueError("invalid exponent interval")
    box = branch(d, equator)
    indices = [certify(d, s, *box).index for s in (lo, hi)]
    if indices != [0, expected]:
        raise ValueError(f"unexpected inertia at {lo}, {hi}: {indices}")
    return f"d={d} N={len(equator) + 2} s=({lo}, {hi}) index 0 -> {expected}"


def run():
    grid = 1 << 24
    lines = [
        crossing(m + 1, simplex(m), Q(k, grid), Q(k + 1, grid), m)
        for m, k in ((2, 354789849), (3, 495651722), (5, 845467902))
    ]
    step = Q(1, grid)
    lines.append(crossing(3, pentagon(), 2 - step, 2 + step, 2))
    # The axial Fourier calculation proves singularity. Failure alone would
    # not establish it. Check that the verifier rejects both singular boxes.
    for s in (0, 2):
        try:
            certify(3, s, *branch(3, pentagon()))
        except ValueError as error:
            if str(error) not in ("no contraction", "singular midpoint"):
                raise
        else:
            raise ValueError("certified a singular pentagonal bipyramid")
    lines.append("d=3 N=7 log and s=2 singular boxes rejected")
    for polygon in even_polygons():
        index = certify(3, 2, *branch(3, polygon)).index
        if index != len(polygon) - 3:
            raise ValueError("unexpected polygonal bipyramid index")
        lines.append(f"d=3 N={len(polygon) + 2} s=2 index {index}")
    return "\n".join(lines)

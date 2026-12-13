"""Certify local saddle-node bifurcations by continuing in a spatial coordinate.

A column replacement turns E(x,t)=0 into a regular implicit system even at det D_x E=0.
The chart proves that a pair is lost or gained, including the determinant signs
on both branches. No completeness assumption about the remaining path enters.
"""

from fractions import Fraction as Q
from functools import cache
import json
from math import isqrt

XYZ = range(3)
SITES = ((-35180, -27373, -20165), (-5642, 44608, -21436),
         (-274, 705, 84585), (40862, -17404, -19749))
CHARGES = (26712, 28010, 100000, 26274)

# Spatial parameter (zero-based), approximate (x,y,z,t) in units of 10^-20.
# All digits are proposals. The proof only uses the checks below.
SEEDS = (
    (0, (1366561948587910771, -567475406014724723, 1093515848295919413, 4374804304057335)),
    (1, (-217629869615775107, 1617219333705616633, 1145725467961532469, 4679006678189956)),
    (0, (-1221087421116863892, -916559206698361592, 1108377245927154092, 4679301991090711)),
    (1, (21144742537307078, -133037745338624391, -222744477528133086, -1073955591873721)),
)


class Interval:
    def __init__(self, lo, hi=None):
        self.lo = Q(lo)
        self.hi = self.lo if hi is None else Q(hi)
        if self.lo > self.hi:
            raise ValueError("reversed interval")

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        b = interval(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return other + (-self)

    def __mul__(self, other):
        b = interval(other)
        products = (self.lo * b.lo, self.lo * b.hi, self.hi * b.lo, self.hi * b.hi)
        return Interval(min(products), max(products))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = interval(other)
        if b.lo <= 0 <= b.hi:
            raise ValueError("division across zero")
        return self * Interval(1 / b.hi, 1 / b.lo)

    def __abs__(self):
        return max(-self.lo, self.hi)

    def inverse_root(self):
        if self.lo <= 0:
            raise ValueError("distance not bounded away from zero")
        k = 10**36
        return Interval(Q(isqrt(k*k // self.hi), k),
                        Q(1 + isqrt(k*k // self.lo), k))


def interval(x):
    return x if isinstance(x, Interval) else Interval(x)


def dot(a, b):
    return sum(x * y for x, y in zip(a, b, strict=True))


def replace_column(matrix, p, vec):
    return [[vec[i] if j == p else row[j] for j in XYZ] for i, row in enumerate(matrix)]


def det(matrix):
    a, b, c = matrix
    return sum(a[i] * (b[j] * c[k] - b[k] * c[j]) for i, j, k in
               ((0, 1, 2), (1, 2, 0), (2, 0, 1)))


def solve(matrix, rhs):
    d = det(matrix)
    return [det(replace_column(matrix, j, rhs)) / d for j in XYZ]


def terms(box):
    for site, q0 in zip(SITES, CHARGES, strict=True):
        y = [box[i] - Q(site[i], 100000) for i in XYZ]
        s = dot(y, y)
        inv3 = s.inverse_root() / s
        base = Q(q0, 100000)
        yield y, s, inv3 * (base + box[3] * (1 - base)), inv3 * (1 - base)


def system(box, p):
    """Return E, A = D_x E with column p replaced by E_t, and E_{x_p}."""
    e = [0] * 3
    a = [[0] * 3 for _ in XYZ]
    t = [0] * 3
    for y, s, w, wt in terms(box):
        for i in XYZ:
            e[i] += w * y[i]
            t[i] += wt * y[i]
            for j in XYZ:
                a[i][j] += w * (int(i == j) - 3 * y[i] * y[j] / s)
    return e, replace_column(a, p, t), [row[p] for row in a]


def curvature(box, p, a, first):
    """Implicit second derivative from A u'' = -D²E[(x',t'),(x',t')]."""
    v = first.copy()
    v[p] = 1
    rhs = [0] * 3
    for y, s, w, wt in terms(box):
        b = dot(v, y) / s
        c = 15 * b * b - 3 * dot(v, v) / s
        for i in XYZ:
            rhs[i] -= (w * (c*y[i] - 6*b*v[i])
                       + 2*wt*first[p]*(v[i] - 3*b*y[i]))
    return solve(a, rhs)[p]


def chart(centre, p, h, r):
    """Krawczyk inclusion for every |x_p - centre_p| <= h, other radii r."""
    point = [Interval(c) for c in centre]
    radii = [r] * 4
    radii[p] = h
    box = [Interval(c - b, c + b) for c, b in zip(centre, radii, strict=True)]
    e, a0, _ = system(point, p)
    _, a, col = system(box, p)
    mid = [[(z.lo + z.hi) / 2 for z in row] for row in a0]
    eye = [[int(i == j) for j in XYZ] for i in XYZ]
    inverse = zip(*(solve(mid, v) for v in eye), strict=True)
    for i, row in enumerate(inverse):
        defect = sum(abs(eye[i][j] - dot(row, v)) for j, v in enumerate(zip(*a)))
        if abs(dot(row, e)) + h * abs(dot(row, col)) + r * defect >= r:
            raise ValueError("failed uniform Krawczyk inclusion")
    return box, a, solve(a, [-z for z in col])


def certify(p, seed):
    """Enclose the unique fold and certify two local counts at rational t.

    The uniform contraction gives a single graph y(s) for s = x_p - centre_p,
    where y replaces x_p with t. Invertibility of A gives smoothness, and
    Cramer's rule gives t' = -det(D_x E) / det(A).

    Let d be the sign of t'' and f(s) = d * (t(s) - centre_t). The two charts
    give |f(0)| <= r, |f'(0)| < eps and f'' > 1 over [-h,h]. Hence there is
    one minimum at |s| < eps, with value between -r - eps²/2 and r. At both
    endpoints f >= -r - eps*h + h²/2. Each level between this minimum and
    h²/4 occurs twice with opposite slopes (except the minimum itself).
    This also places the singular root strictly inside the larger chart.
    """
    if p not in XYZ or len(seed) != 4:
        raise ValueError("bad chart coordinates")
    centre = [Q(x, 10**20) for x in seed]
    h = Q(1, 10**6)
    r = Q(1, 10**18)
    _, _, at_centre = chart(centre, p, 0, r)
    box, a, first = chart(centre, p, h, 3*h)
    slope = abs(at_centre[p])
    second = curvature(box, p, a, first)
    eps = Q(1, 10**15)
    level = h * h / 4
    if not (slope < eps < h and r + eps*eps/2 < 2*r < level and
            level < -r - eps*h + h*h/2):
        raise ValueError("inconclusive endpoint separation")
    d = 1 if second.lo > 1 else -1 if second.hi < -1 else 0
    determinant = det(a)
    orientation = 1 if determinant.lo > 0 else -1 if determinant.hi < 0 else 0
    if not d or not orientation:
        raise ValueError("failed fold transversality or curvature")
    t = centre[3]
    left = orientation * d
    return {
        "axis": p,
        "centre_xyzt": list(map(str, centre)),
        "chart_radii_xyzt": [str(h if i == p else 3*h) for i in range(4)],
        "fold_t": [str(t - 2*r), str(t + 2*r)],
        "t_two": str(t + d*level),
        "t_zero": str(t - d*level),
        "det_DE_left_right": [left, -left],
        "curvature_sign": d,
    }


@cache
def audit():
    charts = [certify(p, seed) for p, seed in SEEDS]
    intervals = sorted(tuple(map(Q, x["fold_t"])) for x in charts)
    if any(a[1] >= b[0] for a, b in zip(intervals, intervals[1:])):
        raise ValueError("fold brackets overlap")
    return charts


def patches():
    """Certified closed (lower, upper) boxes in x, y, z, t order."""
    boxes = []
    for record in audit():
        c = list(map(Q, record["centre_xyzt"]))
        r = list(map(Q, record["chart_radii_xyzt"]))
        boxes.append((tuple(x - b for x, b in zip(c, r, strict=True)),
                      tuple(x + b for x, b in zip(c, r, strict=True))))
    return boxes


if __name__ == "__main__":
    print(json.dumps(audit(), sort_keys=True))

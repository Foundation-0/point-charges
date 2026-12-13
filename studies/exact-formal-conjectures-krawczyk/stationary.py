"""Interval gradient, Hessian, Krawczyk inclusion and inertia for |D|²."""
import sys
from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations_with_replacement
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from atiyah import rows
from dyadic import S, U, Z, Interval, require
from gaussian import ONE, ZERO, add, mul, neg, norm2


@lru_cache(None)
def pairs(n):
    return tuple(combinations_with_replacement(range(n), 2))


class Jet:
    """A scalar, its gradient, and the upper triangle of its Hessian."""

    __slots__ = ("v", "g", "h")

    def __init__(self, v, g, h):
        self.v, self.g, self.h = v, g, h

    def __neg__(self):
        return Jet(-self.v, [-x for x in self.g], [-x for x in self.h])

    def __add__(self, b):
        if type(b) is int:
            return Jet(self.v + U*b, self.g, self.h)
        return Jet(self.v + b.v, [x+y for x, y in zip(self.g, b.g)],
                   [x+y for x, y in zip(self.h, b.h)])

    __radd__ = __add__

    def __sub__(self, b):
        return self + (-b)

    def __mul__(self, b):
        if type(b) is int:
            return self if b == 1 else Jet(self.v*b, [x*b for x in self.g],
                                           [x*b for x in self.h])
        return Jet(self.v*b.v,
                   [x*b.v + y*self.v for x, y in zip(self.g, b.g)],
                   [x*b.v + y*self.v + self.g[i]*b.g[j] + self.g[j]*b.g[i]
                    for (i, j), x, y in zip(pairs(len(self.g)), self.h, b.h)])

    __rmul__ = __mul__

    def chain(self, value, first, second):
        return Jet(value, [x*first for x in self.g],
                   [x*first + self.g[i]*self.g[j]*second
                    for (i, j), x in zip(pairs(len(self.g)), self.h)])

    def sqrt(self):
        r = self.v.sqrt()
        t = (r*2).reciprocal()
        return self.chain(r, t, -(t*t*t*2))

    def reciprocal(self):
        t = self.v.reciprocal()
        return self.chain(t, -(t*t), t*t*t*2)


def laplace(matrix):
    """Expand along the last row, sharing minors with the same column set."""
    minors = [ONE]
    for mask in range(1, 1 << len(matrix)):
        row = matrix[mask.bit_count() - 1]
        columns = mask
        value = ZERO
        while columns:
            j = columns.bit_length() - 1
            term = mul(row[j], minors[mask ^ (1 << j)])
            value = add(value, term if (mask ^ columns).bit_count() % 2 == 0 else neg(term))
            columns ^= 1 << j
        minors.append(value)
    return minors[-1]


def objective(points):
    # A single nonsingular chart per edge throughout the evaluation box.
    scale = 1

    def lift(x, y, z):
        nonlocal scale
        r = (x*x + y*y + z*z).sqrt()
        if z.v.lo > 0:
            t = (r + z).reciprocal()
            u, v = ONE, (x*t, -y*t)
        else:
            t = (r - z).reciprocal()
            u, v = (x*t, y*t), ONE
        scale = scale * (norm2(u) + norm2(v))
        return u, v

    a, b = laplace(rows(points, lift))
    t = scale.reciprocal()
    return norm2((a*t, b*t))


def evaluate(centre, radius, axes, parameters=()):
    """Differentiate only along axes. Parameters range independently."""
    n = len(axes)
    points = []
    for i, p in enumerate(centre):
        point = []
        for j, x in enumerate(p):
            axis = i, j
            w = radius if axis in axes or axis in parameters else Q(0)
            require(type(x) in (int, Q) and type(w) in (int, Q), "inexact input")
            v = Interval(((x-w)*S)//1, -((-(x+w)*S)//1))
            g = [U if k == axis else Z for k in axes]
            point.append(Jet(v, g, [Z]*len(pairs(n))))
        points.append(point)
    return objective(points)


def inverse_and_index(h):
    """Symmetric elimination. Pivots are the diagonal in a congruence."""
    n = len(h)
    a = [row + [Q(i == j) for j in range(n)] for i, row in enumerate(h)]
    index = 0
    for i in range(n):
        pivot = a[i][i]
        require(pivot != 0, "zero leading minor")
        index += pivot < 0
        a[i] = [x/pivot for x in a[i]]
        for j in range(n):
            if i != j:
                a[j] = [x - a[j][i]*y for x, y in zip(a[j], a[i])]
    r = [row[n:] for row in a]
    require(all(sum(r[i][j]*h[j][k] for j in range(n)) == (i == k)
                for i in range(n) for k in range(n)), "inverse identity")
    return r, index


def certify(centre, radius, normal=False):
    require(radius > 0 and centre[:2] == [(0, 0, 0), (1, 0, 0)], "invalid gauge")
    moving = range(2, len(centre))
    if normal:
        require(all(y == z == 0 for _, y, z in centre), "expected a line")
        axes = [(i, j) for i in moving for j in (1, 2)]
        parameters = [(i, 0) for i in moving]
    else:
        require(centre[2][1] > radius and centre[2][2] == 0, "singular gauge")
        axes = [(i, j) for i in moving for j in range(3) if (i, j) != (2, 2)]
        parameters = []
    n = len(axes)
    box = evaluate(centre, radius, axes, parameters)
    h = [[None]*n for _ in axes]
    for (i, j), x in zip(pairs(n), box.h):
        h[i][j] = h[j][i] = x
    r, index = inverse_and_index([[x.mid() for x in row] for row in h])
    # At any collinear centre rotation by pi negates all transverse variables.
    gradient = [Z]*n if normal else evaluate(centre, Q(0), axes).g
    widths = [sum(x.rad() for x in row) for row in h]
    errors = [abs(x.mid()) + x.rad() for x in gradient]

    def bound(vector):
        return max(sum(abs(x)*y for x, y in zip(row, vector)) for row in r)

    rho = bound(widths)
    image = rho + bound(errors)/radius
    require(rho < 1 and image < 1, "failed Krawczyk test")
    return n, index, rho, image, box.v


def enclosure(points, radius=Q(0)):
    """Value alone. Allow every coordinate to vary for the bound checks."""
    coords = [(i, j) for i in range(len(points)) for j in range(3)]
    return evaluate(points, radius, [], coords).v


def inequalities(points, radius=Q(0)):
    value = enclosure(points, radius)
    deleted = U
    for i in range(len(points)):
        deleted = deleted * enclosure(points[:i] + points[i+1:], radius)
    n = len(points)
    require(value.lo > S, "unit margin unresolved")
    require(value.lo**(n-2) > deleted.hi*S**(n-3), "deletion margin unresolved")
    return value


def seeds():
    # Only guesses. All coordinates are rational, including surrogates for radicals.
    def root(x):
        return Q(isqrt((x*S*S)//1), S)

    half = Q(1, 2)
    h = root(3)/2
    c = (root(5)-1)/4
    s = root(1-c*c)
    edge = [(0, 0, 0), (1, 0, 0)]
    triangle = edge + [(half, h, 0)]
    square = edge + [(1, 1, 0), (0, 1, 0)]
    yield "triangle", triangle, 2
    yield "square", square, 4
    yield "tetrahedron", triangle + [(half, h/3, root(Q(2, 3)))], 5
    yield "pentagon", edge + [(1+c, s, 0), (half, s+2*c*s, 0), (-c, s, 0)], 6
    z = Q(890397230319939831017330459, 10**27)
    yield "square-pyramid", square + [(half, half, z)], 7
    z = Q(5968237137522838297303491, 10**25)
    yield "bipyramid", triangle + [(half, h/3, z), (half, h/3, -z)], 8


def bracket(value, d=10**9):
    return f"[{value.lo*d//S},{-(-value.hi*d//S)}]/{d}"


def main():
    for name, points, expected in seeds():
        radius = Q(1, 1 << 44)
        dim, index, rho, image, value = certify(points, radius)
        require(dim == 3*len(points)-7 and index == expected, "wrong inertia")
        require(rho <= image < Q(1, 1 << 24), "weak inclusion")
        inequalities(points, radius)
        print(f"{name} index={index}/{dim} rho<=K/r<2^-24 |D|^2 in {bracket(value)}")
    for n in (3, 4, 5):
        line = [(i, 0, 0) for i in range(n)]
        dim, index, rho, image, _ = certify(line, Q(1, 1 << 24), normal=True)
        require(dim == 2*(n-2) and index == 0 and rho <= image < Q(1, 32),
                "transverse minimum failed")
        print(f"line n={n} transverse index=0/{dim} rho<=K/r<1/32")


if __name__ == "__main__":
    main()

"""Exact normalised Atiyah determinants and the two modulus inequalities."""
import sys
from fractions import Fraction as Q
from itertools import combinations
from math import isqrt, prod
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from dyadic import require
from gaussian import ONE, ZERO, add, conj, det, mul, neg, norm2


def rational_sqrt(s):
    require(s > 0, "coincident points")
    r = Q(isqrt(s.numerator), isqrt(s.denominator))
    require(r*r == s, "irrational distance")
    return r


def unit_lift(x, y, z):
    """Solve |a|²=2(1-z/r) in Q[i] on these finite fixtures."""
    r = rational_sqrt(x*x + y*y + z*z)
    if r == z:
        return ONE, ZERO
    u, v = (x/r, y/r), (1 - z/r, 0)
    s = norm2(u) + norm2(v)
    # The planar case always has s = 2. The few tilted edges have small s.
    d = s.denominator
    m = s.numerator * d
    for i in range(isqrt(m) + 1):
        j = isqrt(m - i*i)
        if i*i + j*j == m:
            inverse = (Q(i, d)/s, -Q(j, d)/s)
            u, v = mul(u, inverse), mul(v, inverse)
            require(norm2(u) + norm2(v) == 1, "lift is not unit")
            return u, v
    raise ArithmeticError("no rational unit lift in this chart")


def extend(p, u, v):
    """Multiply p by (u t - v) in ascending degree."""
    return [add(mul(a, neg(v)), mul(b, u))
            for a, b in zip(p + [ZERO], [ZERO] + p)]


def rows(points, lift):
    polynomials = [[ONE] for _ in points]
    for i, j in combinations(range(len(points)), 2):
        direction = [b - a for a, b in zip(points[i], points[j])]
        u, v = lift(*direction)
        polynomials[i] = extend(polynomials[i], u, v)
        polynomials[j] = extend(polynomials[j], neg(conj(v)), conj(u))
    return polynomials


def determinant(points):
    if any(len(p) != 3 or any(type(x) not in (int, Q) for x in p) for p in points):
        raise TypeError("expected rational triples")
    return det(rows([tuple(map(Q, p)) for p in points], unit_lift))


def audit(label, points, equality=False):
    n = len(points)
    value = determinant(points)
    squared = norm2(value)
    deleted = prod(norm2(determinant(p)) for p in combinations(points, n-1))
    require(squared >= 1 and squared**(n-2) >= deleted, f"bound failed: {points}")
    require((squared == 1) == equality and (squared**(n-2) == deleted) == equality,
            "unexpected sharpness")
    print(f"{label} n={n} |D|^2={squared} deletion-product={deleted}")
    return squared


def fan(parameters):
    return [((Q(t) - Q(1, t))/2, 0, 0) for t in parameters] + [(0, 1, 0)]


# All pair distances are rational, including the two off-axis points' 6/5.
SPATIAL = [(0, 0, 0), (Q(3, 4), 0, 0), (0, 1, 0),
           (0, Q(7, 25), Q(24, 25)), (-Q(4, 3), 0, 0)]


def main():
    for n in (3, 4, 5):
        line = [(i, 0, 0) for i in range(n)]
        require(determinant(line) == ONE, "collinear convention")
        audit("line", line, True)
        audit("spatial" if n > 3 else "triangle", SPATIAL[:n])
    a, b = 158563, 158564
    trap = [((a*a-1)*b, 0, 0), ((b*b-1)*a, 0, 0), (0, 2*a*b, 0)]
    require(max(map(max, trap)) < 2**53, "inexact trap inputs")
    exact = audit("scaled-trap", trap)
    require(exact == (1 + Q(a*(b-a), (a*a+1)*(b*b+1)))**2, "trap value")
    require(determinant([(0, 0, 0), (0, 0, 1)]) == ONE, "north pole")


if __name__ == "__main__":
    main()

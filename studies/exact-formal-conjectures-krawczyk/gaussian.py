"""Fraction-free elimination over Z[i], after clearing row denominators."""
from fractions import Fraction as Q
from itertools import combinations
from math import lcm

ZERO = (0, 0)
ONE = (1, 0)


def add(a, b):
    return a[0] + b[0], a[1] + b[1]


def neg(a):
    return -a[0], -a[1]


def conj(a):
    return a[0], -a[1]


def mul(a, b):
    x, y = a
    u, v = b
    return x*u - y*v, x*v + y*u


def norm2(a):
    x, y = a
    return x*x + y*y


def exact_div(a, b):
    d = norm2(b)
    x, y = mul(a, conj(b))
    if not d or x % d or y % d:
        raise ArithmeticError("inexact Bareiss division")
    return x // d, y // d


def det(matrix):
    """Entry format (real, imaginary), both int or Fraction."""
    n = len(matrix)
    a = []
    scale = 1
    for row in matrix:
        if len(row) != n or any(len(z) != 2 for z in row):
            raise ValueError("expected square matrix of pairs")
        if any(type(c) not in (int, Q) for z in row for c in z):
            raise TypeError("non-rational entry")
        d = lcm(*(c.denominator for z in row for c in z))
        a.append([(int(x*d), int(y*d)) for x, y in row])
        scale *= d

    previous = ONE
    for k in range(n):
        pivot = next((i for i in range(k, n) if a[i][k] != ZERO), None)
        if pivot is None:
            return Q(0), Q(0)
        if pivot != k:
            a[k], a[pivot] = a[pivot], a[k]
            scale = -scale
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                left = mul(a[k][k], a[i][j])
                right = mul(a[i][k], a[k][j])
                a[i][j] = exact_div(add(left, neg(right)), previous)
        previous = a[k][k]
    return Q(previous[0], scale), Q(previous[1], scale)


def psd(a):
    """Check all principal minors, returning True iff the PSD matrix is PD."""
    indices = range(len(a))
    if not a or any(len(row) != len(a) for row in a):
        raise ValueError("expected nonempty square matrix")
    if any(a[i][j] != conj(a[j][i]) for i in indices for j in indices):
        raise ValueError("matrix is not Hermitian")
    for size in range(1, len(a)+1):
        for subset in combinations(indices, size):
            x, y = det([[a[i][j] for j in subset] for i in subset])
            if y != 0 or x < 0:
                raise ValueError("bad principal minor")
    return x > 0

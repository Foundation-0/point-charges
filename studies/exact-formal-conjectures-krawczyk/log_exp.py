"""Interval evaluation of tr exp(n log A + k log B) for the search family."""
from fractions import Fraction as Q
from functools import lru_cache
from math import factorial

from bmv_replay import diagonal, trace
from dyadic import U, Z, Interval, enclose, require
from gaussian import add, det, mul, psd


def plus(a, b):
    return [[add(x, y) for x, y in zip(v, w)] for v, w in zip(a, b)]


def scale(a, c):
    return [[(x*c, y*c) for x, y in row] for row in a]


def pad(a, error):
    r = enclose(error).hi
    w = Interval(-r, r)
    return [[(x+w, y+w) for x, y in row] for row in a]


def multiply(a, b):
    def dot(v, w):
        s = (Z, Z)
        for x, y in zip(v, w):
            s = add(s, mul(x, y))
        return s

    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def shifted(a, t):
    return [[(x + (t if i == j else 0), y) for j, (x, y) in enumerate(row)]
            for i, row in enumerate(a)]


def cayley(a):
    """Y = (A-4I)/(A+4I) = I - 8 adj(A+4I)/det(A+4I)."""
    b = shifted(a, 4)
    d, im = det(b)
    require(d > 0 and im == 0, "bad resolvent")

    def entry(i, j):
        minor = [row[:i] + row[i+1:] for k, row in enumerate(b) if k != j]
        x, y = det(minor)
        t = (-1)**(i+j) * 8 / d
        return enclose(int(i == j) - t*x), enclose(-t*y)

    return [[entry(i, j) for j in range(len(a))] for i in range(len(a))]


def log_quarter(a):
    # Spectrum(A) in [1,41] gives ||Y|| <= 5/6.
    residual = shifted(a, -1)
    psd(residual)
    require(trace(residual) <= 40, "spectrum outside log domain")
    y = cayley(a)
    square = multiply(y, y)
    terms = 128
    value = scale(y, 2)
    for j in range(1, terms):
        y = multiply(y, square)
        value = plus(value, scale(y, enclose(Q(2, 2*j+1))))
    r = Q(5, 6)
    k = 2*terms + 1
    return pad(value, 2*r**k/(k*(1-r*r)))


def exp_trace(h):
    # ||H|| <= 60. Taylor on H/64, bound the tail geometrically, then square.
    unit = [[(U if i == j else Z, Z) for j in range(len(h))] for i in range(len(h))]
    x = scale(h, enclose(Q(1, 64)))
    value = unit
    for j in range(36, 0, -1):
        value = plus(unit, scale(multiply(value, x), enclose(Q(1, j))))
    value = pad(value, Q(2, factorial(37)))
    for _ in range(6):
        value = multiply(value, value)
    result = Z
    for i, row in enumerate(value):
        result = result + row[i][0]
        require(row[i][1].lo <= 0 <= row[i][1].hi, "nonreal exponential diagonal")
    return result


@lru_cache(None)
def scalar_log(x):
    return log_quarter(diagonal([x]))[0][0]


def log_diagonal(u):
    return [[scalar_log(x) if i == j else (Z, Z) for j in range(len(u))]
            for i, x in enumerate(u)]


def logarithmic_trace(u, v, n, q):
    # log A = q log U, k log B = q log V. Restore the scalar shifts.
    require(1 <= q*(n+1) <= 20 and n > 0 and q > 0, "exponential norm bound")
    h = plus(scale(log_diagonal(u), n*q), scale(log_quarter(v), q))
    return exp_trace(h) * 4**(q*(n+1))

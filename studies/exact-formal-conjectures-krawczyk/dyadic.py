"""Outward integer intervals shared by both analytic verifiers."""
from fractions import Fraction as Q
from math import isqrt


def require(condition, message):
    if not condition:
        raise ArithmeticError(message)


S = 1 << 128


class Interval:
    """Closed [lo/S, hi/S]. All non-exact operations round outwards."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo, self.hi = lo, hi

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        return Interval(self.lo + other.lo, self.hi + other.hi)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if type(other) is int:
            a, b = self.lo*other, self.hi*other
            return Interval(min(a, b), max(a, b))
        p = (self.lo*other.lo, self.lo*other.hi, self.hi*other.lo, self.hi*other.hi)
        return Interval(min(p)//S, -(-max(p)//S))

    def reciprocal(self):
        require(self.lo > 0, "denominator not positive throughout box")
        return Interval(S*S//self.hi, -(-S*S//self.lo))

    def sqrt(self):
        require(self.lo > 0, "possible collision")
        return Interval(isqrt(S*self.lo), isqrt(S*self.hi) + 1)

    def mid(self):
        return Q(self.hi + self.lo, 2*S)

    def rad(self):
        return Q(self.hi - self.lo, 2*S)


Z = Interval(0, 0)
U = Interval(S, S)


def enclose(value):
    if type(value) not in (int, Q):
        raise TypeError("expected a rational")
    return Interval((value*S)//1, -((-value*S)//1))

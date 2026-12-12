"""Exact rational root, inertia, energy and separation checks.

All endpoints are Fractions. In the hot loops we store their numerators
over a common denominator U. Approximate elimination proposes a matrix C.
Only outward interval operations and integer bounds decide acceptance.
"""

from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt

BITS = 144
U = 1 << BITS


def require(condition, message):
    if not condition:
        raise ValueError(message)


def rational(x):
    require(type(x) in (int, Q), "expected rational input")
    return Q(x)


class Interval:
    """Closed dyadic interval. Constructor takes scaled integers."""

    __slots__ = ("lo", "hi")

    def __init__(self, lo, hi):
        self.lo = lo
        self.hi = hi

    @staticmethod
    def enclose(a, b):
        a = rational(a) * U
        b = rational(b) * U
        require(a <= b, "reversed interval")
        return Interval(a // 1, -(-b // 1))

    def bounds(self):
        return Q(self.lo, U), Q(self.hi, U)

    def __add__(self, y):
        return Interval(self.lo + y.lo, self.hi + y.hi)

    def __sub__(self, y):
        return Interval(self.lo - y.hi, self.hi - y.lo)

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __mul__(self, y):
        a, b = self.lo, self.hi
        c, d = y.lo, y.hi
        p, q, r, s = a*c, a*d, b*c, b*d
        return Interval(min(p, q, r, s) >> BITS, -(-max(p, q, r, s) >> BITS))

    def reciprocal(self):
        require(self.lo * self.hi > 0, "division across zero")
        return Interval(U*U // self.hi, -(-U*U // self.lo))

    def sqrt(self):
        require(self.lo >= 0, "negative radicand")
        return Interval(isqrt(self.lo * U), isqrt(self.hi * U) + 1)

    def power(self, s):
        """Nonnegative dyadic exponent on a positive base."""
        s = rational(s)
        require(s >= 0 and s.denominator & (s.denominator - 1) == 0,
                "expected nonnegative dyadic power")
        v, w = self, ONE
        for _ in range(s.denominator.bit_length() - 1):
            v = v.sqrt()
        k = s.numerator
        while k:
            if k & 1:
                w = w * v
            k >>= 1
            if k:
                v = v * v
        return w


ZERO = Interval(0, 0)
ONE = Interval(U, U)
TWO = ONE + ONE
HALF = Interval(U // 2, U // 2)


def log_unit(t):
    # log(t) = 2 atanh((t-1)/(t+1)), 1 <= t <= 2.
    z = (t - ONE) * (t + ONE).reciprocal()
    square = z * z
    total = ZERO
    for k in reversed(range(1, 101, 2)):
        total = total * square + Interval(U // k, -(-U // k))
    # Tail <= 2 * (1/3)^101 / (1 - 1/9) < 1/U.
    return TWO * z * total + Interval(0, 1)


LOG2 = log_unit(TWO)


def log_endpoint(x):
    power = x.bit_length() - 1 - BITS
    t = Q(x, U) / Q(2)**power
    return log_unit(Interval.enclose(t, t)) + Interval(power * U, power * U) * LOG2


def log_interval(x):
    require(x.lo > 0, "log outside domain")
    return Interval(log_endpoint(x.lo).lo, log_endpoint(x.hi).hi)


def pair_energy(r, s, end):
    inv = r.reciprocal()
    term = inv.power(rational(s) / 2)
    if end != s:
        # At any fixed positive base, the power is monotone in s.
        right = inv.power(rational(end) / 2)
        term = Interval(min(term.lo, right.lo), max(term.hi, right.hi))
    return term, inv


def dot(x, y):
    return sum((a * b for a, b in zip(x, y)), ZERO)


def chart(d, signs, center, radius, *, unpin=False):
    """Build each site, its first and second partials, and the column offset."""
    offset = 0
    sites = []
    for i, sign in enumerate(signs):
        m = d - 1 if unpin and i else min(i, d - 1)
        u = [Interval.enclose(v - radius, v + radius)
             for v in center[offset:offset + m]]
        require(len(u) == m, "too few coordinates")
        if 0 < i < d - 1 and not unpin:
            require(u[-1].lo > 0, "singular or reversed frame")
        # x + sign e_0 = h (sign, u, 0), h = 2/(1+u.u).
        h = TWO * (ONE + dot(u, u)).reciprocal()
        pole = ONE if sign == 1 else -ONE
        shifted = [h * pole] + [h * v for v in u] + [ZERO] * (d - m - 1)
        point = [shifted[0] - pole] + shifted[1:]
        first = []
        second = []
        for j in range(m):
            first.append([h * ((ONE if k == j + 1 else ZERO) - u[j] * v)
                          for k, v in enumerate(shifted)])
        # Differentiate (1+u.u)(x+sign e_0) = 2(sign,u,0) twice.
        for j in range(m):
            row = []
            for k in range(j + 1):
                row.append([-h * (u[j]*b + u[k]*a + (v if j == k else ZERO))
                            for a, b, v in zip(first[j], first[k], shifted)])
            second.append(row)
        sites.append((point, first, second, offset))
        offset += m
    require(offset == len(center), "too many coordinates")
    return sites


def derivatives(sites, s, size, *, full=True, upper=None, gradient_slope=False):
    """Derivatives of E_s/s (of E_log itself when s=0).

    With gradient_slope, compute only the s derivative of the gradient.
    """
    g = [ZERO] * size
    H = [[ZERO] * size for _ in range(size)]
    energy = ZERO
    distances = []
    s = rational(s)
    end = s if upper is None else rational(upper)
    require(s == end or 0 < s < end, "invalid parameter interval")
    require(not gradient_slope or (s > 0 and not full), "invalid slope request")
    factor = Interval.enclose(s + 2, end + 2)
    for i, (x, dx, ddx, a) in enumerate(sites):
        for y, dy, ddy, b in sites[:i]:
            r = TWO * (ONE - dot(x, y))
            require(r.lo > 0, "possible collision")
            term, inv = pair_energy(r, s, end)
            weight = term * inv
            if gradient_slope:
                weight = -HALF * log_interval(r) * weight
            dt = [(a+j, dot(v, y)) for j, v in enumerate(dx)]
            dt.extend((b+j, dot(x, v)) for j, v in enumerate(dy))
            for j, v in dt:
                g[j] = g[j] + weight * v
            if not full:
                continue
            distances.append(r)
            if s:
                energy = energy + term
            else:
                energy = energy - HALF * log_interval(r)
            # t=x.y, E'' = w*((s+2)/r dt dt^T + d²t).
            outer = factor * weight * inv
            for j, v in dt:
                p = outer * v
                for k, w in dt:
                    if k <= j:
                        H[j][k] = H[j][k] + p * w
            for offset, dd, other in ((a, ddx, y), (b, ddy, x)):
                for j, row in enumerate(dd, offset):
                    for k, vec in enumerate(row, offset):
                        H[j][k] = H[j][k] + weight * dot(vec, other)
            for j, v in enumerate(dx, a):
                for k, w in enumerate(dy, b):
                    H[j][k] = H[j][k] + weight * dot(v, w)
    for j in range(size):
        for k in range(j):
            H[k][j] = H[j][k]
    return g, H, energy, distances


def inverse(H):
    """Dyadic proposal via pivoted Gauss-Jordan. No rounding trust here."""
    n = len(H)
    A = [[(x.lo + x.hi) // 2 for x in row] +
         [U if i == j else 0 for j in range(n)] for i, row in enumerate(H)]
    for j in range(n):
        k = max(range(j, n), key=lambda i: abs(A[i][j]))
        A[j], A[k] = A[k], A[j]
        pivot = A[j][j]
        require(pivot, "singular midpoint")
        rhs = [x * U // pivot for x in A[j][j+1:]]
        A[j][j+1:] = rhs
        for i, row in enumerate(A):
            if i != j:
                m = row[j]
                row[j+1:] = [x - ((m * y) >> BITS) for x, y in zip(row[j+1:], rhs)]
    return [row[n:] for row in A]


def krawczyk(C, g, H, radius):
    """Bound |Cg|_i + radius sum_j |I-CH|_ij, in units of 1/U²."""
    norm = 0
    for i, row in enumerate(C):
        def magnitude(column, target):
            lo = hi = target
            for v, x in zip(row, column):
                if v >= 0:
                    lo -= v * x.hi
                    hi -= v * x.lo
                else:
                    lo -= v * x.lo
                    hi -= v * x.hi
            return max(-lo, hi)

        # H is symmetric, so its rows are its columns.
        total = sum(magnitude(col, U*U if i == j else 0) for j, col in enumerate(H))
        require(total < U*U, "no contraction")
        require(magnitude(g, 0) < radius * (U*U - total), "Krawczyk image escapes")
        norm = max(norm, total)
    return Q(norm, U*U)


def inertia(H):
    """Interval LDL^T with symmetric diagonal pivoting, lower triangle only."""
    A = [row[:] for row in H]
    negative = 0
    active = list(range(len(A)))
    while active:
        k = max(active, key=lambda i: max(A[i][i].lo, -A[i][i].hi))
        if A[k][k].lo <= 0 <= A[k][k].hi and len(active) > 1:
            # An indefinite block can have zero diagonal. Replace e_k by
            # e_k + e_l via congruence before trying the pivot again.
            k, l = max(((i, j) for i in active for j in active if j < i),
                       key=lambda ij: abs(A[ij[0]][ij[1]].lo + A[ij[0]][ij[1]].hi))
            A[k][k] = A[k][k] + A[l][l] + TWO * A[k][l]
            for i in active:
                if i != k:
                    a, b = max(k, i), min(k, i)
                    A[a][b] = A[a][b] + A[max(l, i)][min(l, i)]
        active.remove(k)
        pivot = A[k][k]
        require(pivot.lo * pivot.hi > 0, "unresolved inertia pivot")
        negative += pivot.hi < 0
        inv = pivot.reciprocal()
        column = [A[max(i,k)][min(i,k)] for i in active]
        for a, i in enumerate(active):
            multiplier = column[a] * inv
            for b, j in enumerate(active[:a+1]):
                A[i][j] = A[i][j] - multiplier * column[b]
    return negative


@dataclass(frozen=True)
class Proof:
    index: int
    norm: Q
    energy: tuple
    fingerprint: tuple
    asymmetric: bool


def fingerprint(distances):
    """Enclose order statistics, even if distances cross inside the box."""
    return tuple(zip(sorted(r.lo for r in distances), sorted(r.hi for r in distances)))


def separated(left, right):
    return any(b < c or d < a for (a, b), (c, d) in zip(left, right))


def asymmetric(distances, sites, d):
    # A distinct distance profile at each point forces any symmetry to fix
    # each point. Prove full span too, to rule out a pointwise reflection.
    if not any(x[-1].lo > 0 or x[-1].hi < 0 for x, *_ in sites[d-1:]):
        return False
    profiles = [[] for _ in sites]
    edges = iter(distances)
    for i, profile in enumerate(profiles):
        for j in range(i):
            r = next(edges)
            profile.append(r)
            profiles[j].append(r)
    rows = list(map(fingerprint, profiles))
    return all(separated(row, other) for i, row in enumerate(rows) for other in rows[:i])


def certify(d, s, signs, center, radius):
    require(type(d) is int and d in (3, 4, 6) and d <= len(signs) <= 20, "bad dimension")
    require(all(type(x) is int and x in (-1, 1) for x in signs) and signs[0] == 1,
            "bad chart signs")
    s, radius = rational(s), rational(radius)
    require(0 <= s <= 64 and not (s.denominator & (s.denominator - 1))
            and s.denominator <= 2**24, "expected dyadic exponent")
    require(radius > 0, "nonpositive radius")
    center = list(map(rational, center))
    n = len(center)
    sites = chart(d, signs, center, radius)
    _, H, energy, distances = derivatives(sites, s, n)
    g = derivatives(chart(d, signs, center, Q(0)), s, n, full=False)[0]
    norm = krawczyk(inverse(H), g, H, radius)
    return Proof(inertia(H), norm, energy.bounds(), fingerprint(distances),
                 asymmetric(distances, sites, d))

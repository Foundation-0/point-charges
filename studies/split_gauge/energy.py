"""Rational enclosures of the parity-cube energy and its first two t derivatives.

Use s=0 for logarithmic energy. Input t is a Fraction or a closed rational
interval. Nonconstant output intervals are rounded outwards only for printing.
"""

from collections import Counter
from dataclasses import dataclass
from fractions import Fraction as Q
from functools import cache
from itertools import combinations, product
from math import comb, isqrt, prod


MARGINS = {0: Q(1, 100), 1: Q(1, 40), 2: Q(1, 14), 4: Q(1, 5), 6: Q(2, 5)}


@dataclass(frozen=True)
class Interval:
    lo: Q
    hi: Q

    def __post_init__(self):
        if not all(type(x) in (int, Q) for x in (self.lo, self.hi)) or self.lo > self.hi:
            raise ValueError("expected ordered rational endpoints")

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __add__(self, other):
        b = box(other)
        return Interval(self.lo + b.lo, self.hi + b.hi)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        b = box(other)
        p = (self.lo*b.lo, self.lo*b.hi, self.hi*b.lo, self.hi*b.hi)
        return Interval(min(p), max(p))

    __rmul__ = __mul__

    def __truediv__(self, other):
        b = box(other)
        if b.lo <= 0 <= b.hi:
            raise ValueError("division by an interval spanning zero")
        return self * Interval(Q(1, b.hi), Q(1, b.lo))

    def __rtruediv__(self, other):
        return box(other) / self

    def __pow__(self, n):
        if type(n) is not int or n < 0 or self.lo < 0:
            raise ValueError("expected non-negative base and integer exponent")
        return Interval(self.lo**n, self.hi**n)

    def sqrt(self):
        grid = 2**96
        lower = isqrt(self.lo * grid**2 // 1)
        upper = isqrt(self.hi * grid**2 // 1)
        return Interval(Q(lower, grid), Q(upper + (upper**2 < self.hi * grid**2), grid))

    def __str__(self):
        if self.lo == self.hi:
            return str(self.lo)
        scale = 10**18
        return f"[{Q(self.lo*scale // 1, scale)},{Q(-(-self.hi*scale // 1), scale)}]"

    def encloses(self, other):
        return self.lo <= other.lo <= other.hi <= self.hi


def box(x):
    return x if isinstance(x, Interval) else Interval(x, x)


@cache
def _log_unit(x):
    """Bound log(x) by the atanh series with a geometric majorant."""
    if not 1 <= x <= 2:
        raise ValueError("logarithm argument outside reduced range")
    z = Q(x - 1, x + 1)
    y = 2 * sum(z**i / i for i in range(1, 49, 2))
    return Interval(y, y + 2*z**49/(49*(1-z*z)))


def _log(x):
    if x <= 0:
        raise ValueError("non-positive squared distance")
    power = 0
    while x < 1:
        x *= 2
        power -= 1
    while x > 2:
        x = Q(x, 2)
        power += 1
    return _log_unit(x) + power * _log_unit(2)


@cache
def shells(m):
    """Group unordered pairs by squared chord 4(a + bt + ct²)/(m + kt²)."""
    if type(m) is not int or m not in (3, 4, 5, 6):
        raise ValueError("expected dimension 3 to 6")
    k = 2 * (m // 2)
    half = k // 2
    counts = {}
    for i, j, e in product(range(half + 1), range(half + 1), range(m-k + 1)):
        h = i + j
        if h + e == 0:
            continue
        b, c = (0, k-h) if h % 2 else (2*(i-j), h)
        key = h+e, b, c
        count = 2**(m-1)*comb(half, i)*comb(half, j)
        counts[key] = counts.get(key, 0) + count
    if sum(counts.values()) != comb(2**m, 2):
        raise RuntimeError("pair count mismatch")
    return tuple(counts.items())


def check_chords(m):
    """Reconstruct each chord polynomial by direct coordinate subtraction."""
    k = m//2
    signs = product((-1, 1), repeat=m)
    eta = [1]*k + [-1]*k + [0]*(m % 2)
    vectors = []
    for x in signs:
        p = prod(x[:2*k])
        vectors.append([(u, u*p*v) for u, v in zip(x, eta)])
    counts = Counter()
    for x, y in combinations(vectors, 2):
        delta = [((i-j)//2, (r-s)//2) for (i, r), (j, s) in zip(x, y)]
        counts[sum(i*i for i, j in delta), sum(2*i*j for i, j in delta),
               sum(j*j for i, j in delta)] += 1
    if dict(shells(m)) != counts:
        raise RuntimeError("chord polynomial multiplicities disagree")


def evaluate(m, t, s):
    """Return enclosures of (energy, slope, curvature) from chord polynomials."""
    t = box(t)
    if type(s) is not int or s not in (0, 1, 2, 4, 6) or not 0 <= t.lo <= t.hi < 1:
        raise ValueError("expected s in {0,1,2,4,6} and 0 <= t < 1")
    k = 2 * (m // 2)
    d = m + k*t**2
    energy = slope = curvature = box(Q(0))
    for (a, b, c), count in shells(m):
        q = 4*(a + t*(b + c*t))/d
        if q.lo <= 0:
            raise ValueError("subdivide t to certify positive distances")
        dq = (4*(b + 2*c*t) - 2*k*t*q)/d
        ddq = (8*c - 2*k*q - 4*k*t*dq)/d
        if s == 0:
            value = -Interval(_log(q.lo).lo, _log(q.hi).hi)/2
            first = -1/(2*q)
        else:
            value = 1/(q.sqrt() if s == 1 else q**(s//2))
            first = -s*value/(2*q)
        second = -(s+2)*first/(2*q)
        energy += count*value
        slope += count*first*dq
        curvature += count*(second*dq*dq + first*ddq)
    return energy, slope, curvature


def _five(t, s):
    """Remove the collision pole and a positive factor from the five-cube slope."""
    u = 1 - t
    p = Q(2+s, 2)
    total = derivative = box(0)
    for (a, b, c), count in shells(5):
        if (a, b, c) == (2, -4, 2):
            scale = 1/(box(2).sqrt()*2) if s == 1 else Q(1, 2**int(p))
            total += count * scale * (20 + 16*t)
            derivative += count * scale * 16
            continue
        # Centre the quadratic to avoid cancellation in intervals near t=1.
        q = a + t*(b+c*t) if b >= 0 else a-2 + 2*u**2
        n = -5*b + t*(8*a - 10*c + 4*b*t)
        dn = 8*a - 10*c + 8*b*t
        weight = count*u**s / (q*q.sqrt() if s == 1 else q**int(p))
        total += weight*u*n
        derivative += weight*(u*(dn - p*n*(b+2*c*t)/q) - (s+1)*n)
    return total, derivative


def certify_five(s):
    """Cover [0,1] by rational boxes proving uniqueness of the interior minimum."""
    a, b, c = Q(1, 16), Q(1, 5), Q(1, 4)
    # The scaled slope vanishes at zero, so bound its derivative there.
    todo = [(0, a, 1, -1), (a, b, 0, -1), (b, c, 1, 1), (c, 1, 0, 1)]
    while todo:
        lo, hi, order, sign = todo.pop()
        if (sign * _five(Interval(lo, hi), s)[order]).lo > 0:
            continue
        if hi-lo < Q(1, 2**16):
            raise RuntimeError("unresolved five-cube monotonicity")
        mid = Q(lo+hi, 2)
        todo.extend(((lo, mid, order, sign), (mid, hi, order, sign)))


def check_stretch(t, s):
    """Stretch the neutral coordinate at the constrained five-cube minimum."""
    d = 5 + 4*t**2
    result = box(0)
    for (a, b, c), count in shells(5):
        p = a + t*(b+c*t)
        # Since c has the parity of i+j, a-c detects a neutral sign flip.
        e = (a-c) % 2
        result += count*(p-e*d)/(p*p.sqrt() if s == 1 else p**(1+s//2))
    if result.hi >= -16*Q(2, 5):
        raise RuntimeError("five-cube stretch bound failed")


def _slope_sum(m, t, s):
    """Drop the common positive factor in E' at a rational bisection point."""
    k = 2 * (m // 2)
    d = m + k*t*t
    result = Q(0)
    for (a, b, c), count in shells(m):
        p = a + t*(b+c*t)
        n = 2*k*t*p - d*(b+2*c*t)
        result += count*n/(p*box(p).sqrt() if s == 1 else p**(1+s//2))
    return box(result)


def minimum(m, s):
    """Isolate the minimiser using uniqueness proved in energy.md."""
    if m == 3:
        return box(Q(0))
    if m == 4:
        return box(5).sqrt() - 2
    if m == 5:
        certify_five(s)
    lo, hi = Q(1, 6), Q(1, 4)
    if evaluate(m, lo, s)[1].hi >= 0 or evaluate(m, hi, s)[1].lo <= 0:
        raise RuntimeError("critical point outside bracket")
    for _ in range(56):
        mid = (lo + hi)/2
        slope = _slope_sum(m, mid, s)
        if slope.hi < 0:
            lo = mid
        elif slope.lo > 0:
            hi = mid
        elif slope.lo == slope.hi == 0:
            return box(mid)
        else:
            raise RuntimeError("unresolved slope sign")
    # Recheck the sharp bracket with the original chain rule.
    if evaluate(m, lo, s)[1].hi >= 0 or evaluate(m, hi, s)[1].lo <= 0:
        raise RuntimeError("critical point outside refined bracket")
    return Interval(lo, hi)


def four_at_balance(s, energy, slope, curvature):
    """Check the common stationary value using the two coincident shells."""
    if not slope.lo <= 0 <= slope.hi or curvature.lo <= 0:
        raise RuntimeError("four-cube stationarity check failed")
    if s != 1:
        factor = {0: 1, 2: 5, 4: Q(65, 4), 6: Q(525, 16)}[s]
        if not curvature.encloses(factor * (9 + 4*box(5).sqrt())):
            raise RuntimeError("four-cube curvature mismatch")
    if s in (2, 4, 6):
        p = s//2
        # Pair 1/(2-2z)^p and 1/(2+2z)^p at z²=1/5.
        g = Q(2, 2**p) * sum(Q(comb(p, j), 5**(j//2)) for j in range(0, p+1, 2))
        exact = Q(8, 4**p) + Q(32, 2**p) + 40*g/Q(4, 5)**p
        if not energy.lo <= exact <= energy.hi or (s == 2 and exact != 68):
            raise RuntimeError("four-cube energy mismatch")
        energy = box(exact)
    return energy, box(0), curvature


def check_twist():
    """Check the two-angle descent certificate of energy.md."""
    terms = Counter()
    for a, b in combinations(product((-1, 1), repeat=4), 2):
        u, v = a[0]*a[1], b[0]*b[1]
        dot = (a[0]*b[0] + a[1]*b[1])//2
        skew = (a[0]*b[1] - a[1]*b[0])//2
        tail = (a[2]*b[2] + a[3]*b[3])//2
        if prod(a) == prod(b):
            if u != v:
                terms["same", prod(a), skew*u] += 1
        elif u == v:
            terms["cos", dot] += 1
        else:
            terms["sin", tail, skew*u] += 1
    expected = {("cos", i): 16 for i in (-1, 1)}
    for i, j in product((-1, 1), repeat=2):
        expected["same", i, j] = expected["sin", i, j] = 8
    if terms != expected:
        raise RuntimeError("unexpected twist terms")
    # Endpoint bounds from the normalised derivatives at log and s=2.
    r = Q(1, 5)
    low = Q(3, 10) - r/(1-r)
    high = Q(3, 10) + r*(1+3*r)/(1-r)**3
    if low - r/2 + r*high/4 != -Q(3, 800) or Q(3, 10) - r/(1-r)**2 != -Q(1, 80):
        raise RuntimeError("twist descent bound mismatch")


def main():
    check_twist()
    print("m", "t", "s", "E", "dE", "ddE", "min_t", sep="\t")
    for m in (3, 4, 5, 6):
        check_chords(m)
        for s in (0, 1, 2, 4, 6):
            root = minimum(m, s)
            if m == 5:
                check_stretch(root, s)
            sample = evaluate(m, Q(1, 6), s)
            print(m, "1/6", s or "log", *sample, root, sep="\t")
            if m in (4, 6):
                t = (box(m+1).sqrt() - 2)/(m-3)
                result = evaluate(m, t, s)
                if m == 4:
                    result = four_at_balance(s, *result)
                else:
                    witness = evaluate(m, Q(4, 19), s)[0]
                    if s == 2 and not result[0].encloses((389284 - 29184*box(7).sqrt())/259):
                        raise RuntimeError("six-cube energy mismatch")
                    if (witness.hi + MARGINS[s] >= min(result[0].lo, sample[0].lo)
                            or sample[1].hi >= 0 or result[1].lo <= 0):
                        raise RuntimeError("six-cube separation failed")
                print(m, f"t{m}*", s or "log", *result, root, sep="\t")


if __name__ == "__main__":
    main()

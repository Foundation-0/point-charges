"""Certify all tangent eigenvalue bins by character reduction and integer signs.

The input gives a centre in units of 10^-7 and a count for each disjoint
bin of radius one unit. The certificate need not supply eigenvectors.
"""
from csv import DictReader
from fractions import Fraction
from math import isqrt
from pathlib import Path
import sys

UNIT = 1 << 104
GRID = 10**7


class Interval:
    """Closed dyadic intervals. All four products are rounded outwards."""

    __slots__ = ('lo', 'hi')

    def __init__(self, a, b):
        if b < a:
            raise ValueError('empty interval')
        self.lo, self.hi = a, b

    def __add__(self, other):
        if type(other) is int:
            other = exact(other)
        return Interval(self.lo + other.lo, self.hi + other.hi)

    __radd__ = __add__

    def __neg__(self):
        return Interval(-self.hi, -self.lo)

    def __sub__(self, other):
        return self + (-other)

    def __mul__(self, other):
        if type(other) is int:
            a, b = self.lo * other, self.hi * other
            return Interval(min(a, b), max(a, b))
        products = (self.lo * other.lo, self.lo * other.hi,
                    self.hi * other.lo, self.hi * other.hi)
        return Interval(min(products) // UNIT, -(-max(products) // UNIT))

    __rmul__ = __mul__

    def inverse(self):
        if self.lo <= 0:
            raise ValueError('non-positive divisor')
        return Interval(UNIT**2 // self.hi, -(-UNIT**2 // self.lo))

    def sqrt(self):
        return Interval(isqrt(self.lo * UNIT), isqrt(self.hi * UNIT) + 1)


def exact(a, b=1):
    q = Fraction(a, b) * UNIT
    return Interval(q // 1, -(-q // 1))


def dot(a, b):
    return sum(u*v for u, v in zip(a, b))


def frames(m, tag):
    """Householder columns in the unsigned coordinates of the two parities."""
    if isinstance(tag, Interval):
        t = tag
    else:
        t = {'1/6': exact(1, 6), 't4*': exact(5).sqrt() - 2,
             't6*': (exact(7).sqrt() - 2)*exact(1, 3)}[tag]
    h = m // 2
    signs = [1]*h + [-1]*h + [0]*(m % 2)
    frames_by_parity = {}
    for p in (1, -1):
        a = [1 + (p*z)*t for z in signs]
        norm_inv = dot(a, a).sqrt().inverse()
        x = [u * norm_inv for u in a]
        v = x[:-1] + [x[-1] + 1]
        scale = v[-1].inverse()
        cols = [[exact(int(i == j)) - v[i]*v[j]*scale for i in range(m)]
                for j in range(m-1)]
        frames_by_parity[p] = x, cols
    return frames_by_parity


def character(mask, word):
    return 1 - 2*((mask & word).bit_count() % 2)


def multiply_signs(a, word):
    return [x*character(1 << j, word) for j, x in enumerate(a)]


def kernel(inv, s):
    """First two derivatives in the cosine, allowing dyadic exponents."""
    power = Fraction(s, 2)
    if power < 0 or power.denominator & (power.denominator-1):
        raise ValueError('expected a nonnegative dyadic exponent')
    root = inv
    for _ in range(power.denominator.bit_length()-1):
        root = root.sqrt()
    a = exact(s or 1)*inv
    n = power.numerator
    while n:
        if n & 1:
            a = a * root
        root = root * root
        n >>= 1
    return a, exact(s+2)*a*inv


def coefficients(m, tag, s):
    """Return diagonal and relative-sign blocks for the geodesic Hessian."""
    frame = frames(m, tag)
    size = m-1
    parity = (1 << (m - m % 2)) - 1
    for p, (x, left) in frame.items():
        diag = [[exact(0) for _ in left] for _ in left]
        for r in range(1, 1 << m):
            q = p*character(parity, r)
            y, right = frame[q]
            z = multiply_signs(y, r)
            c = dot(x, z)
            inv = (exact(2) - 2*c).inverse()
            a, b = kernel(inv, s)
            u = [dot(col, z) for col in left]
            rotated = [multiply_signs(col, r) for col in right]
            v = [dot(col, x) for col in rotated]
            off = []
            for i in range(size):
                row = []
                for j in range(size):
                    diag[i][j] += b*u[i]*u[j] - (a*c if i == j else 0)
                    row.append(a*dot(left[i], rotated[j]) + b*u[i]*v[j])
                off.append(row)
            yield p, q, r, off
        yield p, p, 0, diag


def blocks(m, tag, s):
    """Restrict to one character of the subgroup preserving parity at a time."""
    entries = list(coefficients(m, tag, s))
    d = 2*(m-1)
    for mask in range(1 << m):
        if mask & (1 << (m - m % 2 - 1)):
            continue
        lo = [[0]*d for _ in range(d)]
        hi = [[0]*d for _ in range(d)]
        for p, q, r, block in entries:
            sign = character(mask, r)
            for i, row in enumerate(block, 0 if p == 1 else m-1):
                for j, x in enumerate(row, 0 if q == 1 else m-1):
                    lo[i][j] += x.lo if sign == 1 else -x.hi
                    hi[i][j] += x.hi if sign == 1 else -x.lo
        # Intersect transpose enclosures before choosing the symmetric centre.
        centre = [[0]*d for _ in range(d)]
        error = 0
        for i in range(d):
            radius = 0
            for j in range(d):
                a, b = max(lo[i][j], lo[j][i]), min(hi[i][j], hi[j][i])
                if a > b:
                    raise ValueError('inconsistent symmetric enclosures')
                centre[i][j] = (a+b)//2
                radius += b - centre[i][j]
            error = max(error, radius)
        yield centre, error


def characteristic(matrix):
    """Faddeev–LeVerrier recursion on the integer centre."""
    n = len(matrix)
    coef = [1]
    acc = [row[:] for row in matrix]
    for i in range(1, n+1):
        c, rem = divmod(-sum(acc[j][j] for j in range(n)), i)
        if rem:
            raise RuntimeError('non-integral characteristic coefficient')
        coef.append(c)
        if i < n:
            for j in range(n):
                acc[j][j] += c
            acc = [[dot(row, col) for col in zip(*acc)] for row in matrix]
    return coef


def above(polynomial, x):
    """Descartes is exact for real-rooted polynomials. Shift by x via Horner."""
    a = polynomial.copy()
    for j in range(1, len(a)):
        for i in range(1, len(a)-j+1):
            a[i] += a[i-1]*x
    if not a[-1]:
        raise ValueError('endpoint root')
    signs = [v > 0 for v in a if v]
    return sum(u != v for u, v in zip(signs, signs[1:]))


def slope(m, t, s):
    """Differentiate the Gram entries of one vertex against all other vertices."""
    k = m - m % 2
    eta = [1]*(k//2) + [-1]*(k//2) + [0]*(m-k)
    z = exact(t)
    scale = (m + k*z*z).inverse()
    result = exact(0)
    for word in range(1, 1 << m):
        p = character((1 << k)-1, word)
        signs = multiply_signs([1]*m, word)
        a = sum(signs)
        b = (1+p)*dot(signs, eta)
        c = p*sum(signs[:k])
        cosine = (a + z*(b+c*z))*scale
        derivative = (b+2*c*z-2*k*z*cosine)*scale
        first, _ = kernel((exact(2)-2*cosine).inverse(), s)
        result += first*derivative
    return result


def minimum_box(m, s, bounds):
    if m == 3 and bounds == [0]:
        return exact(0)
    a, b = bounds
    if not Fraction(1, 6) < a < b < Fraction(1, 4):
        raise ValueError('wrong minimum range')
    if slope(m, a, s).hi >= 0 or slope(m, b, s).lo <= 0:
        raise ValueError('uncertified minimum bracket')
    return Interval(exact(a).lo, exact(b).hi)


def verify_bins(m, tag, s, bins, bounds=None):
    dim = (1 << m)*(m-1)
    if any(n <= 0 for _, n in bins) or sum(n for _, n in bins) != dim:
        raise ValueError('incorrect tangent dimension')
    if any(b-a <= 2 for (a, _), (b, _) in zip(bins, bins[1:])):
        raise ValueError('overlapping or unordered bins')
    stationary = tag == 't4*' or (tag == 'min' and m in (3, 6))
    rotations = m*(m-1)//2 if stationary else 0
    if any(abs(v) <= 1 and (v or n != rotations) for v, n in bins):
        raise ValueError('unresolved sign')
    counts = [0]*len(bins)
    point = minimum_box(m, s, bounds) if tag == 'min' else tag
    for matrix, error in blocks(m, point, s):
        poly = characteristic(matrix)
        for i, (v, _) in enumerate(bins):
            left = -(-(v-1)*UNIT // GRID) + error
            right = (v+1)*UNIT // GRID - error
            if left >= right:
                raise ValueError('insufficient interval precision')
            counts[i] += above(poly, left) - above(poly, right)
    if counts != [n for _, n in bins]:
        raise ValueError(f'uncertified eigenvalue counts for {(m, tag, s)}')
    # At stationary points the independent rotations give exact zeros.
    neg = sum(n for v, n in bins if v < 0)
    zero = sum(n for v, n in bins if not v)
    if zero != rotations or (tag == 't4*' and neg != 6):
        raise ValueError('unexpected saddle index')
    return neg, zero, dim-neg-zero


def crossings():
    """Certify changes of inertia at fixed t and along the six-cube minimum."""
    for numerator, expected in ((17388156, 128), (17388157, 122),
                                (103981656, 122), (103981658, 113)):
        s = Fraction(numerator, 2**25)
        negative = 0
        for matrix, error in blocks(6, '1/6', s):
            poly = characteristic(matrix)
            positive = above(poly, error)
            if positive != above(poly, -error):
                raise ValueError('unresolved crossing endpoint')
            negative += len(matrix) - positive
        if negative != expected:
            raise ValueError('wrong inertia at crossing endpoint')
        print(6, '1/6', s, negative, 0, 320-negative)

    # Continue along the stationary branch, allowing 15 rotation modes.
    for numerator, centre, expected in ((369047, 2075919544735334, 110),
                                        (369048, 2075919684307252, 101)):
        s = Fraction(numerator, 65536)
        bounds = [Fraction(centre+i, 10**16) for i in (-50, 50)]
        point = minimum_box(6, s, bounds)
        negative = positive = 0
        for matrix, error in blocks(6, point, s):
            poly = characteristic(matrix)
            positive += above(poly, error)
            negative += len(matrix) - above(poly, -error)
        if negative != expected or positive + negative != 305:
            raise ValueError('wrong inertia along the stationary branch')
        print(6, 'min', s, negative, 15, positive)


def verify(path):
    cases = {(m, t, s) for m in range(3, 7)
             for t in (['1/6', f't{m}*'] if m % 2 == 0 else ['1/6'])
             for s in ('log', '1', '2', '4', '6')}
    cases.update((m, 'min', s) for m, tag, s in list(cases)
                 if tag == '1/6' and m != 4)
    with Path(__file__).with_name('energy.tsv').open(encoding='ascii') as f:
        minima = {(int(row['m']), row['s']): [Fraction(x) for x in
                  row['min_t'].strip('[]').split(',')]
                  for row in DictReader(f, delimiter='\t') if row['t'] == '1/6'}
    header, *rows = path.read_text(encoding='ascii').splitlines()
    if header != 'm\tt\ts\tcentres*10^7:counts':
        raise ValueError('spectrum header')
    for row in rows:
        m, tag, label, data = row.split('\t')
        key = int(m), tag, label
        if key not in cases:
            raise ValueError('extra spectrum')
        cases.remove(key)
        bins = [tuple(map(int, pair.split(':'))) for pair in data.split()]
        result = verify_bins(int(m), tag, 0 if label == 'log' else int(label),
                             bins, minima[int(m), label])
        print(*key, *result)
    if cases:
        raise ValueError('missing spectra')
    crossings()


if __name__ == '__main__':
    verify(Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).with_name('spectrum.tsv'))

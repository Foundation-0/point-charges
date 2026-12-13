"""Exact independent checks for MUTUAL.md and MAXWELL.md. Python standard library."""
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod


def require(test, problem):
    if not test:
        raise ValueError(problem)


def dot(a, b):
    return sum(x*y for x, y in zip(a, b, strict=True))


def minus(a, b):
    return [x-y for x, y in zip(a, b, strict=True)]


def matvec(a, x):
    return [dot(row, x) for row in a]


def det(a):
    if not a:
        return 1
    return sum((-1)**i * v * det([r[:i]+r[i+1:] for r in a[1:]])
               for i, v in enumerate(a[0]) if v)


def inertia(a):
    """Rational diagonalisation. If only off-diagonal pivots remain, add a basis vector."""
    signs = Counter()
    a = [list(map(Q, row)) for row in a]
    while a:
        n = len(a)
        k = next((i for i in range(n) if a[i][i]), None)
        if k is None:
            pair = next(((i, j) for i, j in combinations(range(n), 2) if a[i][j]), None)
            if pair is None:
                signs[0] += n
                break
            k, j = pair
            a[k] = [x+y for x, y in zip(a[k], a[j])]
            for row in a:
                row[k] += row[j]
        p = a[k][k]
        signs[1 if p > 0 else -1] += 1
        keep = [i for i in range(n) if i != k]
        a = [[a[i][j] - a[i][k]*a[j][k]/p for j in keep] for i in keep]
    return signs[1], signs[-1], signs[0]


def shapes():
    # Rational lines through a puncture of the parameter sphere.
    seen = set()
    for a, b, c in product(range(-5, 6), repeat=3):
        d = (a, b, c, -a-b-c)
        if 0 in d:
            continue
        t = tuple(Q(i == 0) - Q(2*a*x, dot(d, d)) for i, x in enumerate(d))
        if 0 not in t:
            seen.add(tuple(sorted(t)))
    return sorted(seen)


def check_shape(t):
    require(sum(t) == dot(t, t) == 1, "sphere")
    u = [1-x for x in t]
    # Reconstruct the sites from distances alone in the rational metric
    # whose basis is p0-p3, p1-p3 and a unit normal.
    r = [[Q(i != j)/(u[i]*u[j]) for j in range(4)] for i in range(4)]
    g = [[(r[i][3]+r[j][3]-r[i][j])/2 for j in range(3)] for i in range(3)]
    require(inertia(g) == (2, 0, 1), "Gram rank")
    g0, g1 = g[:2]
    area = g0[0]*g1[1]-g0[1]**2
    sites = [(1, 0, 0), (0, 1, 0),
             ((g0[2]*g1[1]-g1[2]*g0[1])/area, (g1[2]*g0[0]-g0[2]*g0[1])/area, 0),
             (0, 0, 0)]
    metric = [g0[:2]+[0], g1[:2]+[0], [0, 0, 1]]
    forces = [[Q(0)]*3 for _ in range(4)]
    h = [[Q(0)]*12 for _ in range(12)]
    radial = [[Q(0)]*12 for _ in range(12)]
    for i, j in combinations(range(4), 2):
        x = minus(sites[i], sites[j])
        y = matvec(metric, x)
        require(dot(x, y) == r[i][j], "distance")
        w = t[i]*t[j]/r[i][j]
        for k in range(3):
            forces[i][k] += w*y[k]
            forces[j][k] -= w*y[k]
            for l in range(3):
                for a, b in product((i, j), repeat=2):
                    p, q = 3*a+k, 3*b+l
                    m = w if a == b else -w
                    outer = 3*m*y[k]*y[l]/r[i][j]
                    radial[p][q] += outer
                    h[p][q] += outer - m*metric[k][l]
    require(not any(map(any, forces)), "mutual force")
    plane = [i for i in range(12) if i % 3 != 2]
    def restrict(matrix, idx):
        return [[matrix[i][j] for j in idx] for i in idx]
    require(inertia(h) == (3, 2, 7), "spatial Hessian")
    require(inertia(restrict(h, plane)) == (2, 2, 4), "plane Hessian")
    # Freeze sites 2,3 for a similarity slice, then check the determinant ratio
    # independently using the complementary minor of the diagonal form R.
    b = sum(x/(2-x) for x in t)
    ratio = prod((2-x)/x for x in t)*(b-1)/27
    d = det(restrict(radial, [0, 1, 3, 4]))
    require(d and det(restrict(h, [0, 1, 3, 4])) == ratio*d, "Schur ratio")
    require(2*(1-b) == sum(x*x*(1-x)/(2-x) for x in t) > 0, "inertia gap")
    return sum(x < 0 for x in t)


def maxwell():
    sites = [[0, 0, 0], [2, 0, 0], [1, 3, 0], [1, -2, 5]]
    volume6 = det(sites[1:])
    counts = Counter()
    for a in product(range(1, 5), repeat=4):
        mu = [Q(x, sum(a)) for x in a]
        centre = [dot(col, mu) for col in zip(*sites)]
        v = [minus(p, centre) for p in sites]
        r = [dot(x, x) for x in v]
        d = range(3)
        h = [[3*sum(w*x[i]*x[j]/s for w, x, s in zip(mu, v, r)) - (i == j)
              for j in d] for i in d]
        pair = sum(mu[i]*mu[j]*(1-dot(v[i], v[j])**2/(r[i]*r[j]))
                   for i, j in combinations(range(4), 2))
        triple = volume6**2*prod(mu)*dot(mu, r)/prod(r)
        require(sum(h[i][i] for i in d) == 0 and det(h) == 2-9*pair+27*triple,
                "Maxwell determinant")
        counts[inertia(h)] += 1
    require(set(counts) == {(1, 2, 0), (2, 1, 0)}, "both Morse indices")
    return sorted(counts.items())


def polynomial_checks():
    # Degree <= 7. Eight distinct values certify each identity.
    for x in range(-3, 5):
        factors = [-2*(x-1)*(x**4+2*x**3+3*x**2+6*x+3),
                   2*(x-1)**2*(x+1)*(x**4+2*x**3+x*x+2*x+1),
                   2*x*x*(x-1)*(3*x**4+6*x**3+3*x*x+2*x+1)]
        for m, f in enumerate(factors, 1):
            d = m*x**3+4-m
            require(f == (x+1)*(d*d+m*x**6+4-m-2*x**3*d)-2*(x*x+x+1)*d,
                    "regular factor")
    # Bidegree <= (4,2) in z,s after using the node equation.
    for z, s in product(range(-2, 3), range(-1, 2)):
        d = 5*z*z-2*s*z-2
        q = 35*z**4-30*d*z*z+3*d*d
        w = 5*z*z-5-3*s*z
        require(5*q+8*w*w == (132*s*s-400)*z*z+360*s*z+260-48*s*5*z**3,
                "quartic square")
    signs = [(1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1)]
    for x in product(range(4), repeat=3):
        require(5*sum(dot(x, y)**3 for y in signs) == 8*15*prod(x), "regular cubic")
    require(det([minus(y, signs[-1]) for y in signs[:3]]) != 0, "wall transversality")
    require([dot(col, [3, -1, -1, -1]) for col in zip(*signs)] == [4]*3, "tilt")
    require(35-30*3+3*9 == -28, "axial quartic")
    counts = set()
    for b in product((-1, 1), repeat=3):
        for c in product((-1, 1), (-2, 2), (-4, 4)):
            tilt = [dot(y, c) for y in signs]
            require([dot(col, tilt) for col in zip(*signs)] == [4*x for x in c],
                    "asymmetric tilt")
            require(len({x+y for x, y in combinations(tilt, 2)}) == 6, "scalene")
            counts.add(3+2*sum(x*y > 0 for x, y in zip(c, b))+2*(prod(b) > 0))
    require(counts == {3, 5, 7, 9, 11}, "splitting signs")


# A separate local algebra calculation. Expand the actual source potentials
# in z0,z1,z2 with z3 eliminated, retaining total degrees <= 6.
def add(a, b, c=1):
    result = defaultdict(Q, a)
    for m, v in b.items():
        result[m] += c*v
    return {m:v for m, v in result.items() if v}


def mul(a, b):
    result = defaultdict(Q)
    for m, v in a.items():
        for n, w in b.items():
            if sum(m)+sum(n) <= 6:
                result[tuple(x+y for x, y in zip(m, n))] += v*w
    return {m:v for m, v in result.items() if v}


def jet(weights):
    t = [Q(v, sum(weights)) for v in weights]
    z = [{tuple(int(i == j) for j in range(3)):Q(1)} for i in range(3)]
    last = {}
    for w, p in zip(t[:3], z):
        last = add(last, p, -w/t[3])
    z.append(last)
    radius = {}
    for w, p in zip(t, z):
        radius = add(radius, mul(p, p), w)
    v = {}
    for w, p in zip(t, z):
        perturbation = add(add({}, p, -2), radius, 1/w-1)
        term = {(0, 0, 0):w}
        for j in range(1, 7):
            term = add({}, mul(term, perturbation), Q(1-2*j, 2*j))
            v = add(v, term)
    require(min(map(sum, v)) == 3, "flatness")
    return v


def length(v, cutoff):
    # Gaussian elimination on the ideal of partials modulo m^cutoff.
    pivots = {}
    monomials = [a for a in product(range(cutoff), repeat=3) if sum(a) < cutoff]
    for i in range(3):
        for m in monomials:
            if sum(m)+2 >= cutoff:
                continue
            row = {tuple(a+b-(j == i) for j, (a,b) in enumerate(zip(k, m))):c*k[i]
                   for k, c in v.items() if k[i] and sum(k)+sum(m) <= cutoff}
            while row:
                key = min(row, key=lambda x: (sum(x), x))
                if key not in pivots:
                    pivots[key] = {k:c/row[key] for k, c in row.items()}
                    break
                row = add(row, pivots[key], -row[key])
    return len(monomials)-len(pivots)


if __name__ == "__main__":
    cases = Counter(check_shape(t) for t in shapes())
    require(set(cases) == {1, 2}, "Radon types")
    print("Free configurations by negative count", sorted(cases.items()))
    print("Fixed tetrahedron by inertia", maxwell())
    polynomial_checks()
    print("Regular factorisations, quartic identity and axial tilt passed")
    for weights, target in [((4, 1, 1, 1), 8), ((2, 2, 1, 1), 10), ((1, 1, 1, 1), 11)]:
        v = jet(weights)
        sizes = [length(v, k) for k in (5, 6)]
        require(sizes == [target, target], ("local algebra", weights, sizes))
        print("Local gradient quotient", weights, sizes)

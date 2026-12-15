"""Exact Euclidean and Poincaré ball determinants for two to four points."""

from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path
import hashlib
import json
import math

checks, failures = [], []


def check(cond, label):
    checks.append(dict(label=label, ok=bool(cond)))
    if not cond:
        failures.append(label)


class Q:
    """Sparse multiquadratic field. Keys are sets of primes, including -1 for i."""

    def __init__(self, x=0):
        if isinstance(x, Q):
            self.d = x.d
        elif isinstance(x, dict):
            self.d = {k: v for k, v in x.items() if v}
        elif isinstance(x, (int, F)):
            self.d = {frozenset(): F(x)} if x else {}
        else:
            raise TypeError(x)

    def __eq__(self, x):
        return self.d == Q(x).d

    def __neg__(self):
        return Q({k: -v for k, v in self.d.items()})

    def __add__(self, x):
        d = self.d.copy()
        for k, v in Q(x).d.items():
            d[k] = d.get(k, 0) + v
        return Q(d)

    __radd__ = __add__

    def __sub__(self, x):
        return self + -Q(x)

    def __rsub__(self, x):
        return Q(x) + -self

    def __mul__(self, x):
        d = {}
        for k, v in self.d.items():
            for l, w in Q(x).d.items():
                d[k ^ l] = d.get(k ^ l, 0) + v * w * math.prod(k & l)
        return Q(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        if n < 0:
            return self.inv() ** (-n)
        return math.prod([self] * n, start=Q(1))

    def flip(self, p):
        return Q({k: -v if p in k else v for k, v in self.d.items()})

    def generators(self):
        return set().union(*self.d)

    def rational(self):
        if self.generators():
            raise ValueError(str(self))
        return self.d.get(frozenset(), F(0))

    def inv(self):
        g = self.generators()
        if not g:
            return Q(1 / self.rational())
        b = self.flip(max(g))
        return b * (self * b).inv()

    def __truediv__(self, x):
        return self * Q(x).inv()

    def __rtruediv__(self, x):
        return self.inv() * x

    def sign(self):
        g = self.generators()
        if -1 in g:
            raise ValueError("nonreal")
        if not g:
            return (self.rational() > 0) - (self.rational() < 0)
        # Compare a and -b sqrt(p) by squaring only for opposite signs.
        p = max(g)
        a = Q({k: v for k, v in self.d.items() if p not in k})
        b = Q({k - {p}: v for k, v in self.d.items() if p in k})
        sa, sb = a.sign(), b.sign()
        if sa * sb >= 0:
            return sa or sb
        return sa * (a * a - p * b * b).sign()

    def __str__(self):
        terms = []
        for k in sorted(self.d, key=lambda k: (len(k), sorted(k))):
            n = math.prod(k - {-1})
            factors = [str(self.d[k])]
            if n > 1:
                factors.append(f"sqrt({n})")
            if -1 in k:
                factors.append("i")
            terms.append("*".join(factors))
        return " + ".join(terms).replace("+ -", "- ") or "0"


I = Q({frozenset([-1]): F(1)})


def root(x):
    x = Q(x).rational()
    if x < 0:
        raise ValueError(x)
    if not x:
        return Q()
    n = x.numerator * x.denominator
    p, s, g = 2, 1, set()
    while p * p <= n:
        while n % (p * p) == 0:
            n //= p * p
            s *= p
        if n % p == 0:
            g.add(p)
            n //= p
        p += 1
    if n > 1:
        g.add(n)
    return Q({frozenset(g): F(s, x.denominator)})


def wedge(u, v):
    return u[0] * v[1] - u[1] * v[0]


def raw(z, n):
    rows = []
    for i in range(n):
        row = [Q(1)]
        for j in range(n):
            if i == j:
                continue
            a, b = z[i, j]
            row = [b * x - a * y for x, y in zip(row + [Q()], [Q()] + row)]
        rows.append(row)
    pairs = list(combinations(range(n), 2))
    num = sum(
        (-1) ** sum(p[i] > p[j] for i, j in pairs)
        * math.prod(rows[i][p[i]] for i in range(n))
        for p in permutations(range(n))
    )
    den = math.prod(wedge(z[i, j], z[j, i]) for i, j in pairs)
    return num, den


def det(z, n):
    a, b = raw(z, n)
    return a / b


def act(z, g):
    (a, b), (c, d) = g
    check(a * d - b * c == 1, "SL determinant")
    w = {k: (a * x + b * y, c * x + d * y) for k, (x, y) in z.items()}
    check(
        all(wedge(w[i, j], w[j, i]) == wedge(z[i, j], z[j, i]) for i, j in z),
        "opposite brackets",
    )
    return w


def invariant(z, n, label):
    d = det(z, n)
    for g in [((1, I), (1, 1 + I)), ((2, 1), (1, 1))]:
        w = act(z, g)
        check(
            w != z and raw(w, n) == raw(z, n),
            label + " numerator and denominator invariant",
        )
    return d


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def diff(x, y):
    return [a - b for a, b in zip(x, y)]


def lorentz(p):
    q = dot(p, p)
    if (1 - q).sign() <= 0:
        raise ValueError("outside ball")
    return [(1 + q) / (1 - q)] + [2 * a / (1 - q) for a in p]


def inner(x, y):
    return dot(x[1:], y[1:]) - x[0] * y[0]


def spin(u):
    check(dot(u, u) == 1, "unit direction")
    x, y, z = u
    return (x + I * y, 1 + z) if z != -1 else (Q(1), Q())


def endpoints(points, space):
    p = [list(map(Q, v)) for v in points]
    z = {}
    if space == "ball":
        X = list(map(lorentz, p))
        check(all(inner(x, x) == -1 for x in X), "hyperboloid")
    for i, j in permutations(range(len(p)), 2):
        v = diff(p[j], p[i])
        if space == "ball":
            c = -inner(X[i], X[j])
            check(
                c
                == 1 + 2 * dot(v, v) / ((1 - dot(p[i], p[i])) * (1 - dot(p[j], p[j]))),
                "cosh distance",
            )
            s = root(c * c - 1)
            N = diff(X[j], [(c - s) * a for a in X[i]])
            check(inner(N, N) == 0 and N[0].sign() > 0, "future null ray")
            u = [a / N[0] for a in N[1:]]
        elif space == "ideal":
            u = p[j]
        else:
            # First-order null ray for scaled points eps*p as eps tends to zero.
            length = root(dot(v, v))
            u = [a / length for a in v]
        z[i, j] = spin(u)
    return z


def triangle(a, b, c):
    a, b, c = map(F, (a, b, c))
    return 1 + (a + b - c) * (a + c - b) * (b + c - a) / (8 * a * b * c)


def euclidean():
    triples = [
        (3, 4, 5),
        (5, 12, 13),
        (8, 15, 17),
        (7, 24, 25),
        (13, 14, 15),
        (5, 5, 6),
        (5, 5, 8),
        (10, 17, 21),
        (3, 4, 7),
        (1, 1, 1),
        (F(3, 2), 2, F(5, 2)),
    ]
    grid = [
        (a, b, c)
        for a in range(1, 10)
        for b in range(1, a + 1)
        for c in range(1, b + 1)
    ][:100]
    results = {}
    for sides in triples + grid:
        a, b, c = sorted(map(F, sides), reverse=True)
        gap = a * b * c - (a + b - c) * (a + c - b) * (b + c - a)
        check(
            gap
            == (a - b) ** 2 * (a + b - c) + c * (a - c) * (b - c)
            == a * (a - b) * (a - c) + b * (b - c) * (b - a) + c * (c - a) * (c - b)
            >= 0,
            "Schur " + str(sides),
        )
        d = triangle(a, b, c)
        if a > b + c:
            check(d < 1, "nonmetric control")
            continue
        x = (b * b + c * c - a * a) / (2 * c)
        z = endpoints([(0, 0, 0), (c, 0, 0), (x, root(b * b - x * x), 0)], "flat")
        check(
            det(z, 3) == d and 1 <= d <= F(9, 8), "triangle determinant " + str(sides)
        )
        check((d == 1) == (a == b + c) and (d == F(9, 8)) == (a == c), "sharp bounds")
        results[",".join(map(str, sides))] = str(d)
    return results


def scale(V, r):
    return [[r * x for x in v] for v in V]


def regular(y):
    return 1 + (1 - y) ** 3 / 8


def triangles():
    eq = [(1, 0, 0), (-F(1, 2), root(3) / 2, 0), (-F(1, 2), -root(3) / 2, 0)]
    right = [(0, 0, 0), (1, 0, 0), (0, 1, 0)]
    flat = det(endpoints(right, "flat"), 3)
    check(flat == (3 + root(2)) / 4, "right flat")
    values = {}
    prev = None
    for r in [F(0), F(1, 10), F(1, 5), F(1, 3), F(1, 2), F(2, 3), F(4, 5), F(1)]:
        mode = "flat" if not r else "ideal" if r == 1 else "ball"
        d = invariant(endpoints(scale(eq, r or 1), mode), 3, "equilateral")
        y = root(3 * r * r / (1 + r * r + r**4))
        check(d == regular(y) and (d - 1).sign() >= 0, "equilateral law " + str(r))
        if prev is not None:
            check((prev - d).sign() > 0, "strict decrease")
        prev = d
        values[str(r)] = str(d)
    ri = {}
    for r in [F(1, 5), F(1, 3), F(1, 2), F(2, 3), F(3, 4)]:
        d = invariant(endpoints(scale(right, r), "ball"), 3, "right")
        check((d - 1).sign() > 0 and (flat - d).sign() > 0, "right curvature " + str(r))
        ri[str(r)] = str(d)
    return dict(equilateral=values, right=ri, right_flat=str(flat))


V = [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)]


def tetra():
    rows = {}
    for r in [F(0), F(1, 10), F(1, 5), F(1, 4), F(1, 3), F(1, 2), root(3) / 3]:
        mode = "flat" if r == 0 else "ideal" if r * r * 3 == 1 else "ball"
        z = endpoints(scale(V, 1 if r == 0 else r), mode)
        d = invariant(z, 4, "tetrahedron")
        y = root(8 * r * r / ((1 - 3 * r * r) ** 2 + 8 * r * r))
        check(d == (1 + (1 - y) ** 3 / 4) ** 2, "tetrahedron law " + str(r))
        faces = [
            det({(i, j): z[f[i], f[j]] for i, j in permutations(range(3), 2)}, 3)
            for f in combinations(range(4), 3)
        ]
        check(all(v == regular(y) for v in faces), "four faces")
        margin = d * d / math.prod(faces)
        check(
            d.sign() > 0 and (d - 1).sign() >= 0 and (margin - 1).sign() >= 0,
            "C1 C2 C3 " + str(r),
        )
        rows[str(r)] = dict(D4=str(d), D3=str(faces[0]), margin=str(margin))
    return rows


def gaussian(x):
    return [(x + x.flip(-1)) / 2, (x - x.flip(-1)) / (2 * I)]


def coords(x):
    a, b = [v.rational() for v in gaussian(x)]
    if a.denominator != 1 or b.denominator != 1:
        raise ValueError(x)
    return [int(a), int(b)]


def witnesses():
    # Klein points v/3. Extend the chord to the sphere at (3*v_j-v_i)/6.
    z = endpoints(scale(V, 1 / (3 + root(6))), "ball")
    w = {}
    for i, j in permutations(range(4), 2):
        x, y, t = [(3 * b - a) // 2 for a, b in zip(V[i], V[j])]
        w[i, j] = (x + I * y, Q(3 + t))
        check(w[i, j] == tuple(3 * a for a in z[i, j]), "integral lift")
    g = ((1, I), (1, 1 + I))
    moved = act(w, g)
    out = {}
    for n in (2, 3, 4):
        a, b = raw(w, n)
        check(raw(moved, n) == (a, b) and (a / b - 1).sign() >= 0, "integral witness")
        check(((a / (-b)) - 1).sign() < 0, "wrong denominator sign")
        out[n] = dict(numerator=coords(a), denominator=coords(b), D=str(a / b))
    return out


def polynomial_checks():
    # Multilinearity reduces the quadratic-row bracket identity to 2^6 inputs.
    basis = [(Q(1), Q()), (Q(), Q(1))]
    for values in product(basis, repeat=6):
        z = dict(zip(permutations(range(3), 2), values))
        a, b, c, d, e, f = values
        num, den = raw(z, 3)
        check(
            num == den + wedge(b, d) * wedge(a, f) * wedge(c, e),
            "three-row bracket expansion",
        )

    # Clear 8abc*w*(w-c) in the planar bracket formula. The residual
    # factors through the vertex equation. Degree at most 5 in each variable.
    def planar(a, b, c, w):
        u, v = F(w, b), F(w - c, a)
        residual = (
            a
            * b
            * c
            * (
                a * b * (u - v) * (1 + v) * (u - 1)
                - 8 * (triangle(a, b, c) - 1) * w * (w - c)
            )
        )
        equation = c * w * w + (a * a - b * b - c * c) * w + b * b * c
        return residual == (a * (w - c) - b * w + c * c) * equation

    check(
        all(planar(*args) for args in product(range(1, 7), repeat=4)),
        "planar factorisation on unisolvent grid",
    )

    # Each spinor is linear in y and s, s²=2+y². At most twelve
    # spinors times a degree-six law. Check both sheets at 19 distinct y.
    for k in range(19):
        y = Q(F(k, 19))
        for sign in [-1, 1]:
            s = sign * root(2 + y * y)
            z = {}
            for i, j in permutations(range(4), 2):
                x, t, h = [(y * (a + b) + (b - a)) / 2 for a, b in zip(V[i], V[j])]
                z[i, j] = (x + I * t, s + h)
            for n, law in [(3, regular(y)), (4, (1 + (1 - y) ** 3 / 4) ** 2)]:
                num, den = raw(z, n)
                check(
                    den != 0 and num == den * law,
                    f"regular polynomial n={n} k={k} sheet={sign}",
                )


def main():
    polynomial_checks()
    check(root(6) * root(10) == 2 * root(15) and I.flip(-1) == -I, "field relations")
    for mode in ["flat", "ball"]:
        for r in [F(1, 5), F(1, 3), F(1, 2), F(2, 3), F(4, 5)]:
            for n in (2, 3, 4):
                line = [(0, 0, t * r) for t in [-1, 0, 1, F(1, 2)][:n]]
                check(
                    invariant(endpoints(line, mode), n, mode) == 1,
                    f"{mode} line {n} {r}",
                )
    cert = dict(
        euclidean=euclidean(),
        triangles=triangles(),
        tetrahedra=tetra(),
        integral=witnesses(),
    )
    cert.update(
        checks_total=len(checks),
        checks=checks,
        failures=failures,
        failures_count=len(failures),
        all_checks_passed=not failures,
    )
    data = (json.dumps(cert, sort_keys=True, separators=(",", ":")) + "\n").encode()
    Path(__file__).with_name("ATIYAH_SUTCLIFFE_H3_CERT.json").write_bytes(data)
    print(
        f"checks={len(checks)} failures={len(failures)} all_checks_passed={json.dumps(not failures)}"
    )
    print("cert_sha256=" + hashlib.sha256(data).hexdigest())
    if failures:
        raise SystemExit(str(failures[:20]))


if __name__ == "__main__":
    main()

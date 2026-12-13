"""Rational Coulomb certificates. Coordinates and charges are in units 1/S."""
from fractions import Fraction as Q
from itertools import combinations, permutations
from math import isqrt


S = 1 << 64
AXES = range(3)
TRIANGLE = tuple((tuple(3 * S * (i == j) for j in AXES), S) for i in AXES)
CENTRE = (S, S, S)
SITES = {
    4: TRIANGLE + ((CENTRE, S >> 10),),
    6: TRIANGLE + (((5*S//4,) * 3, 541*S >> 17),
                   ((3*S//4,) * 3, 541*S >> 17),
                   (CENTRE, S >> 44)),
}
# (a,b,index) proposes every distinct permutation of (a,b,b)/S.
# Newton refinements of the n4-triangle-plus-centre and n6-abk-plus-centre data.
SEEDS = {
    4: ((8298073878104373509, 23521079171512140670, 2),
        (14717279695431587408, 20311476262848533720, 1),
        (21372020519531926701, 16984105850798364074, 2)),
    6: ((11321091561492264009, 22009570329818195420, 2),
        (13958411736633628516, 20690910242247513166, 1),
        (18248211199686521691, 18248211199686521691, 2),
        (18322667403054226810, 18189269593465714243, 1),
        (18409322251183091636, 18465454984972781606, 2),
        (18438064293611541129, 18451083963758556859, 1),
        (18454221538115988274, 18443005341506333287, 2),
        (18457471412065947852, 17770728120821403968, 2),
        (18645276947732581541, 18645276947732581541, 2),
        (18748684490482893177, 18615286680894380611, 1),
        (19351674457012547226, 18664931165768003342, 2)),
}


def require(condition, message):
    if not condition:
        raise ValueError(message)


def product(x, y):
    a, b = x
    c, d = y
    products = a*c, a*d, b*c, b*d
    return min(products), max(products)


def add(x, y):
    return x[0] + y[0], x[1] + y[1]


def distances(box, point):
    """Bounds for S*d and S^2*|d|^2, d = x - point."""
    delta = [(a - t, b - t) for (a, b), t in zip(box, point)]
    lo = sum(max(a, -b, 0)**2 for a, b in delta)
    hi = sum(max(-a, b)**2 for a, b in delta)
    return delta, lo, hi


def weight(q, lo, hi, power):
    """Outward bounds on S times physical charge divided by distance^power."""
    require(lo > 0, "box contains a site")
    numerator = q*q * S**(2 * power)
    return isqrt(numerator // hi**power), isqrt(numerator // lo**power) + 1


def hessian(box, sites):
    """Enclose S^3 times H by interval evaluation of q (3dd^T - r^2 I)/r^5."""
    h = [[(0, 0) for _ in AXES] for _ in AXES]
    for point, q in sites:
        d, lo, hi = distances(box, point)
        w = weight(q, lo, hi, 5)
        for i in AXES:
            for j in range(i + 1):
                a, b = product(d[i], d[j])
                e = (3*a - hi, 3*b - lo) if i == j else (3*a, 3*b)
                h[i][j] = h[j][i] = add(h[i][j], product(w, e))
    return h


def gradient(box, sites):
    """Enclose S^2 times grad V."""
    g = [(0, 0) for _ in AXES]
    for point, q in sites:
        d, lo, hi = distances(box, point)
        a, b = weight(q, lo, hi, 3)
        for i in AXES:
            g[i] = add(g[i], product((-b, -a), d[i]))
    return g


def inverse(m):
    """Cyclic cofactors, transposed."""
    def minor(i, j):
        a, b = (j + 1) % 3, (j + 2) % 3
        c, d = (i + 1) % 3, (i + 2) % 3
        return m[a][c]*m[b][d] - m[a][d]*m[b][c]

    adj = [[minor(i, j) for j in AXES] for i in AXES]
    determinant = sum(m[0][j]*adj[j][0] for j in AXES)
    require(determinant != 0, "singular midpoint")
    r = [[Q(x, determinant) for x in row] for row in adj]
    require(all(sum(r[i][j]*m[j][k] for j in AXES) == (i == k)
                for i in AXES for k in AXES), "inverse identity")
    return r, determinant


def certify(c, radius, sites):
    require(radius > 0, "empty interior")
    box = [(t - radius, t + radius) for t in c]
    h = hessian(box, sites)
    g = gradient([(t, t) for t in c], sites)
    mid = [[Q(a+b, 2*S**3) for a, b in row] for row in h]
    r, det = inverse(mid)
    # R = mid^-1. Bound |I - R H| by |R| rad(H) entrywise.
    widths = [sum(Q(b-a, 2*S**3) for a, b in row) for row in h]
    residual = [Q(max(-a, b), S**2) for a, b in g]

    def norm_bound(vector):
        return max(sum(abs(row[j])*vector[j] for j in AXES) for row in r)

    rho = norm_bound(widths)
    inclusion = rho + norm_bound(residual) * Q(S, radius)
    require(rho < 1, "no contraction")
    require(inclusion < 1, "Krawczyk image not interior")
    # The segment from mid to H stays nonsingular. H is real symmetric
    # with trace zero, so the determinant sign fixes its negative index.
    return 2 if det > 0 else 1, rho, inclusion


def check_local(n, radius):
    sites = SITES[n]
    require(len(sites) == len(set(p for p, _ in sites)) == n, "charge sites")
    require(all(q > 0 for _, q in sites), "charge signs")
    boxes = [(c, index) for a, b, index in SEEDS[n]
             for c in sorted(set(permutations((a, b, b))))]
    for (p, _), (q, _) in combinations(boxes, 2):
        require(max(abs(p[i] - q[i]) for i in AXES) > 2*radius, "overlap")
    results = [certify(c, radius, sites) for c, _ in boxes]
    indices = [i for i, _, _ in results]
    require(indices == [i for _, i in boxes], "wrong Morse index")
    counts = indices.count(1), indices.count(2)
    require(counts == {4: (3, 6), 6: (12, 17)}[n], "wrong counts")
    rho = max(r for _, r, _ in results)
    inclusion = max(k for _, _, k in results)
    return counts, rho, inclusion


def excludes(box, centre, width, sites):
    """Exclude a zero on the slice (a,b,b) by dominance or the mean value theorem."""
    if any(all(a <= x <= b for x, (a, b) in zip(p, box)) for p, _ in sites):
        # Compare q_i / r_i^2 to the sum of all other field magnitudes.
        terms = [(q, *distances(box, p)) for p, q in sites]
        inside = [(q, hi) for q, _, lo, hi in terms if lo == 0]
        if len(inside) != 1:
            return False
        q, hi = inside[0]
        others = sum(v*S // lo + 1 for v, _, lo, _ in terms if lo)
        return q*S // hi > others

    g = gradient([(t, t) for t in centre], sites)
    h = hessian(box, sites)
    # The first two gradient components restricted to (a,b,b) have
    # Jacobian columns u and v, in units 1/S^3.
    u = [h[i][0] for i in (0, 1)]
    v = [add(h[i][1], h[i][2]) for i in (0, 1)]

    def separates(x, y):
        def combine(t):
            return add(product((x, x), t[0]), product((y, y), t[1]))

        def magnitude(interval):
            return max(-interval[0], interval[1])

        lo, hi = combine(g)
        variation = width * (magnitude(combine(u)) + magnitude(combine(v)))
        return max(lo, -hi) * S**2 > variation

    # Rows of twice the midpoint adjugate, then the two coordinate rows.
    return (separates(sum(v[1]), -sum(v[0])) or separates(-sum(u[1]), sum(u[0]))
            or separates(1, 0) or separates(0, 1))


def cover(n, radius):
    """Every equilibrium can be permuted onto this slice (see MAXWELL.md)."""
    sites = SITES[n]
    require(sites[:3] == TRIANGLE and all(x == y == z for (x, y, z), _ in sites[3:]),
            "slice reduction needs the triangle and axial charges")
    require(all(0 <= x <= 3*S for p, _ in sites for x in p), "initial hull")
    edge = 3*S // 2
    stack = [(edge, edge, edge)]
    excluded = covered = 0
    while stack:
        a, b, w = stack.pop()
        if w <= radius and any(max(abs(a-x), abs(b-y)) + w <= radius
                               for x, y, _ in SEEDS[n]):
            covered += 1
            continue
        c = (a, b, b)
        if excludes([(t-w, t+w) for t in c], c, w, sites):
            excluded += 1
            continue
        require(w % 2 == 0, "unresolved cell at precision limit")
        w //= 2
        stack.extend((x, y, w) for x in (a-w, a+w) for y in (b-w, b+w))
    return excluded, covered


def check_fixtures():
    import json
    from pathlib import Path

    folder = Path(__file__).resolve().parents[2] / "certificates"
    for n, name in [(4, "n4-triangle-plus-centre"), (6, "n6-abk-plus-centre")]:
        with (folder / (name + ".json")).open(encoding="utf-8") as file:
            data = json.load(file, parse_float=str)
        sites = [[Q(x, S) for x in p] for p, _ in SITES[n]]
        charges = [Q(q, S) for _, q in SITES[n]]
        require(sites == [list(map(Q, p)) for p in data["sites"]], "site mismatch")
        require(charges == list(map(Q, data["charges"])), "charge mismatch")


def negative_tests(radius):
    a, b, _ = SEEDS[4][0]
    for c, reason in [(CENTRE, "box contains a site"),
                      ((a + 3*radius, b, b), "Krawczyk image not interior")]:
        try:
            certify(c, radius, SITES[4])
        except ValueError as exc:
            require(str(exc) == reason, "unexpected rejection")
        else:
            raise ValueError("accepted a spurious box")
    # A cell containing a certified equilibrium cannot be discarded.
    c = a, b, b
    require(not excludes([(t-radius, t+radius) for t in c], c, radius, SITES[4]),
            "excluded a certified equilibrium")


if __name__ == "__main__":
    import sys

    require(sys.argv[1:] in ([], ["--fixtures"]), "usage: maxwell.py [--fixtures]")
    if sys.argv[1:]:
        check_fixtures()
    radius = S >> 32
    negative_tests(radius)
    for n, bound in [(4, Q(1, 2**23)), (6, Q(1, 2**14))]:
        counts, rho, inclusion = check_local(n, radius)
        require(rho < bound and inclusion < bound, "quantitative bounds")
        excluded, covered = cover(n, radius)
        print(f"Maxwell n={n} equilibria={sum(counts)} (m1,m2)={counts} "
              f"h={Q(radius, S)} rho,K/h<{bound} excluded={excluded} covered={covered}")

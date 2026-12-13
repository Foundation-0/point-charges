"""Independent fixed-point replay of the C certificate predicates."""
import json
from pathlib import Path
import runpy
import sys
from math import isqrt

D = 100_000
Q = (26712, 28010, 100000, 26274)
A = ((-35180, -27373, -20165), (-5642, 44608, -21436),
     (-274, 705, 84585), (40862, -17404, -19749))
# Numerators at denominator 10^10, in the order of the input balls.
CENTRES = (
    (-2121669, 2152063, 15461827), (-54019817, 21157599, -51360507),
    (1420766, -5454650, -25078398), (58347684, -24345723, 45549944),
    (4137847, -32819135, -34199871), (194484393, -80513508, 152888266),
    (39480524, 28742186, -45438123), (-174691403, -131192695, 156058559),
    (-48684101, -35995873, 42669372), (-30712037, 230377343, 160597393),
    (-8838630, 61531254, 43102188),
)
S = 10**14
T = 10**7
XYZ = range(3)


def require(ok):
    if not ok:
        raise ValueError("certificate mismatch")


def ceil(n, d):
    return -(-n // d)


def scale(c, pair):
    x, y = pair
    return (c*x, c*y) if c >= 0 else (c*y, c*x)


def product(a, b):
    p = [x*y for x in a for y in b]
    return min(p) // S, ceil(max(p), S)


def quotient(a, b):
    require(b[0] > 0)
    return (min(x*S // y for x in a for y in b),
            max(ceil(x*S, y) for x in a for y in b))


def plus(a, b):
    return a[0]+b[0], a[1]+b[1]


def local(c):
    """Enclose E(c) and DE on the cube of half-width 10^-6."""
    f = [(0, 0)] * 3
    j = [[(0, 0)] * 3 for _ in XYZ]
    for q, site in zip(Q, A):
        v = [x*(S // D**2) - y*(S // D) for x, y in zip(c, site)]
        sq = sum(x*x for x in v)
        # Common denominator r^5. The three diagonal numerators cancel.
        require(sum(sq - 3*x*x for x in v) == 0)
        for h in (0, S // 10**6):
            u = [(x-h, x+h) for x in v]
            r2 = (sum(max(0, abs(x)-h)**2 for x in v) // S,
                  ceil(sum((abs(x)+h)**2 for x in v), S))
            r = isqrt(S*r2[0]), isqrt(S*r2[1])+1
            w = quotient(quotient((q*(S//D),)*2, r2), r)
            for i in XYZ:
                if h == 0:
                    f[i] = plus(f[i], product(u[i], w))
                    continue
                for k in XYZ:
                    unit = S if i == k else 0
                    b = quotient(product(u[i], u[k]), r2)
                    j[i][k] = plus(j[i][k], product(w, plus((unit,)*2, scale(-3, b))))
    return f, j


def adjugate(m):
    def cofactor(i, k):
        a, b = (i+1) % 3, (i+2) % 3
        u, v = (k+1) % 3, (k+2) % 3
        return m[a][u]*m[b][v] - m[b][u]*m[a][v]
    return [[cofactor(k, i) for k in XYZ] for i in XYZ]


def morse(m, index):
    if any(m[i][k] != m[k][i] for i in XYZ for k in XYZ) or sum(m[i][i] for i in XYZ):
        return False
    p = adjugate(m)
    det = sum(m[0][k]*p[k][0] for k in XYZ)
    return (det < 0 and index == 1) or (det > 0 and index == 2)


def row_bound(i, p, f, j, d):
    def residual(column, target=0):
        lo, hi = zip(*(scale(a, b) for a, b in zip(p, column)))
        return max(abs(target-sum(lo)), abs(target-sum(hi)))

    err = sum(residual(col, d if k == i else 0) for k, col in enumerate(zip(*j)))
    return err + 10**6*residual(f)


def root(c):
    f, j = local(c)
    # B = m/T is an auxiliary matrix. Use B^-1 in the Krawczyk map.
    m = [[(a+b)*T // (2*S) for a, b in row] for row in j]
    m[2][2] = -m[0][0] - m[1][1]
    adj = adjugate(m)
    d = (S // T) * sum(m[0][k]*adj[k][0] for k in XYZ)
    index = 1 if d < 0 else 2
    require(morse(m, index))
    bounds = []
    for i, p in enumerate(adj):
        total = row_bound(i, p, f, j, d)
        # Image in half the cube, hence inside the Euclidean ball.
        require(2*total < abs(d))
        bounds.append(ceil(total * 10**6, abs(d)))
    return (index, *bounds), m, (adj, f, j, d)


def exterior(point, normal, q=Q):
    return min(q) > 0 and all(
        sum(n*(x-y) for n, x, y in zip(normal, point, a)) > 0 for a in A)


def shield(k, h):
    # Use a common lower bound of 3/4 on all pair distances.
    b = 75000
    return (0 < h < b and
            all(sum((x-y)**2 for x, y in zip(A[k], a)) >= b*b
                for i, a in enumerate(A) if i != k) and
            Q[k]*(b-h)**2 > (sum(Q)-Q[k])*h*h)


def cube(n, d, k):
    return d > 0 and 0 <= k and k**3*d <= n < (k+1)**3*d


H = 625


def child(parent, i):
    return tuple(x+(H if (i >> j) & 1 else -H) for j, x in enumerate(parent))


def distance2(c, a):
    return (sum(max(abs(x-y)-H, 0)**2 for x, y in zip(c, a)),
            sum((abs(x-y)+H)**2 for x, y in zip(c, a)))


def radii(near, far, l, u):
    return 0 < l <= u and l*l <= near <= far <= u*u


def box(c, terms, axis):
    if len(terms) != 4 or not 1 <= abs(axis) <= 3:
        return False
    j = abs(axis)-1
    margin = 0
    for a, q, (l, u, w, z) in zip(A, Q, terms):
        near, far = distance2(c, a)
        if not (radii(near, far, l, u) and
                0 <= w <= z and w*u**3 <= q*D**3 <= z*l**3):
            return False
        x = (1 if axis > 0 else -1)*(c[j]-a[j])-H
        margin += x*(w if x >= 0 else z)
    return margin > 0


def witness(c):
    terms = []
    for a, q in zip(A, Q):
        near, far = distance2(c, a)
        l, u = isqrt(near), isqrt(far)+1
        if not l:
            return None
        terms.append((l, u, q*D**3 // u**3, ceil(q*D**3, l**3)))
    for axis in (1, -1, 2, -2, 3, -3):
        if box(c, terms, axis):
            return c, terms, axis
    return None


def octet(parent, children):
    return len(children) == 8 and all(
        proof and proof[0] == child(parent, i) and box(*proof)
        for i, proof in enumerate(children))


def disjoint(a, b):
    return sum((x-y)**2 for x, y in zip(a, b)) > 20000**2


def audit():
    roots, matrices, maps = zip(*(root(c) for c in CENTRES))
    require(sum((-1)**row[0] for row in roots) == -3)
    require(all(disjoint(a, b) for i, a in enumerate(CENTRES) for b in CENTRES[:i]))
    require(all(shield(k, 12500) for k in range(4)))
    point, normal = (0, 0, D), (0, 0, 1)
    for axis in XYZ:
        for sign in (-1, 1):
            n = tuple(sign*int(i == axis) for i in XYZ)
            require(exterior(tuple(x*D for x in n), n))

    n = 0

    def reject(ok):
        nonlocal n
        require(not ok)
        n += 1

    for j in range(4):
        reject(exterior(point, normal, tuple(-x if i == j else x for i, x in enumerate(Q))))
        reject(shield(j, 70000))
    for i, (m, row) in enumerate(zip(matrices, roots)):
        reject(disjoint(CENTRES[i], CENTRES[i]))
        reject(morse(m, 3-row[0]))
        bad = [a[:] for a in m]
        bad[0][0] += 1
        reject(morse(bad, row[0]))
        reject(exterior((i, -i, D), (0, 0, -1)))
        adj, f, j, d = maps[i]
        for h, p in enumerate(adj):
            reject(2*row_bound(h, [-x for x in p], f, j, d) < abs(d))
        k = 10**9+i
        require(cube(k**3*D-1, D, k-1))
        reject(cube(k**3*D-1, D, k))
        # Box [k-1,k+1] x [-1,1]^2 relative to a charge. Binary64
        # spacing is four here, so k-1 rounds to k and breaks inclusion.
        k = 2**54+4*(i+1)
        near, far = (k-1)**2, (k+1)**2+2
        require(radii(near, far, k-1, k+2))
        reject(radii(near, far, k, k+2))

    count = 0
    histogram = [0] * 6
    for x in range(-5, 7):
        for y in range(-5, 7):
            parent = (5000*x, 5000*y, 10000)
            children = [witness(child(parent, i)) for i in range(8)]
            if not all(children):
                continue
            require(octet(parent, children))
            for i, (c, terms, axis) in enumerate(children):
                histogram[2*(abs(axis)-1) + (axis < 0)] += 1
                if count == 0:
                    reject(octet(parent, children[:i]+children[i+1:]))
                    reject(box(c, terms, -axis))
                    for j, (l, u, w, z) in enumerate(terms):
                        for bad in ((l+1, u, w, z), (l, u, w+1, z), (l, u, w, z-1)):
                            reject(box(c, terms[:j]+[bad]+terms[j+1:], axis))
            count += 1
    require(count > 0 and n >= 65)
    return dict(box_axes=histogram, mutants_rejected=n, octets=count,
                roots_index_and_row_ppm=roots)


if __name__ == "__main__":
    report = audit()
    if sys.argv[1:] == ["--tree"]:
        cover = runpy.run_path(str(Path(__file__).with_name("cover.py")))
        cover["geometry"]()
        result, stream = cover["fixed"](0)
        require(sys.stdin.buffer.read(len(stream)+1) == stream)
        tree = result["tree"]
        names = cover["TAGS"]
        report["tree"] = dict(depth=tree["depth"], nodes=tree["nodes"],
                              tags=[tree["tags"][name] for name in names])
    elif len(sys.argv) != 1:
        raise SystemExit("usage: checks.py [--tree]")
    print(json.dumps(report, separators=(",", ":"), sort_keys=True))

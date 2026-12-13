"""Exact dyadic octrees for the four-charge field. All lengths use units 1/S."""

from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations
from math import isqrt, sqrt
from pathlib import Path
import json
import runpy
import sys

S = 10**30
AXES = range(3)


def scaled(r):
    x = Fraction(r) * S
    if x.denominator != 1:
        raise ValueError("coordinate off grid")
    return x.numerator


def vector(row):
    return tuple(map(scaled, row.split()))


# n4_eleven_short. These are the input rationals from Mw4/Points.lean.
Q = vector("3339/12500 2801/10000 1 13137/50000")
A = (
    vector("-1759/5000 -27373/100000 -4033/20000"),
    vector("-2821/50000 1394/3125 -5359/25000"),
    vector("-137/50000 141/20000 16917/20000"),
    vector("20431/50000 -4351/25000 -19749/100000"),
)
CENTRES = (
    vector("-2121669/10000000000 2152063/10000000000 15461827/10000000000"),
    vector("-54019817/10000000000 21157599/10000000000 -51360507/10000000000"),
    vector("710383/5000000000 -109093/200000000 -12539199/5000000000"),
    vector("14586921/2500000000 -24345723/10000000000 5693743/1250000000"),
    vector("4137847/10000000000 -6563827/2000000000 -34199871/10000000000"),
    vector("194484393/10000000000 -20128377/2500000000 76444133/5000000000"),
    vector("9870131/2500000000 14371093/5000000000 -45438123/10000000000"),
    vector("-174691403/10000000000 -26238539/2000000000 156058559/10000000000"),
    vector("-48684101/10000000000 -35995873/10000000000 10667343/2500000000"),
    vector("-30712037/10000000000 230377343/10000000000 160597393/10000000000"),
    vector("-883863/1000000000 30765627/5000000000 10775547/2500000000"),
)

# Further trial centres for the interpolation, each checked from scratch.
TRIALS = {
    0: CENTRES,
    -11000: (
        vector("-0.00025681808011 0.00041793162018 0.00109612729917"),
        vector("-0.00464314595658 0.00179487985904 -0.00440136593308"),
        vector("0.00446482882260 -0.00185848790881 0.00335730907109"),
        vector("0.02007446079077 -0.00830826824691 0.01574398214032"),
        vector("0.00317309825426 0.00226484865993 -0.00370397127204"),
        vector("-0.01800111035685 -0.01351865250434 0.01604783232687"),
        vector("-0.00356499749323 -0.00258850622549 0.00298059391700"),
        vector("-0.00316131801744 0.02372788312555 0.01650826419081"),
        vector("-0.00062299452248 0.00405743023344 0.00278671935343"),
    ),
    44000: (
        vector("-0.00012201876234 0.00000607314049 0.00282623247557"),
        vector("-0.00747781661809 0.00298635745604 -0.00714855248412"),
        vector("0.00006723777504 -0.00025165270639 -0.00376405993031"),
        vector("0.00079442911404 -0.00637841440332 -0.00583468013309"),
        vector("0.00593617277366 0.00440950842966 -0.00670905842417"),
        vector("-0.01359594213933 -0.01020827760964 0.01230240736607"),
        vector("-0.01072881231160 -0.00804850009666 0.00975735127239"),
        vector("-0.00241284240525 0.01798943752774 0.01270033123406"),
        vector("-0.00192207000578 0.01421619872539 0.01009951032354"),
    ),
    46791: (
        vector("-0.00011851383681 -0.00000054889353 0.00289163591610"),
        vector("-0.00758179024646 0.00302980792468 -0.00724985961390"),
        vector("0.00006420303377 -0.00024372164532 -0.00382832152804"),
        vector("0.00081208574279 -0.00651834275661 -0.00594800549406"),
        vector("0.00603302870533 0.00448379588845 -0.00681536978946"),
        vector("-0.01224926713483 -0.00919450983365 0.01111782293379"),
        vector("-0.01217241194319 -0.00913662111804 0.01104964488286"),
    ),
    50000: (
        vector("-0.00011466001303 -0.00000777797365 0.00296533956186"),
        vector("-0.00769866704948 0.00307863924411 -0.00736381829525"),
        vector("0.00006085111409 -0.00023511955011 -0.00390071547221"),
        vector("0.00083184542788 -0.00667475342178 -0.00607496689595"),
        vector("0.00614170360738 0.00456711450212 -0.00693476378363"),
    ),
    1000000000: (
        vector("0.00011945016377 -0.00029253719784 0.37237953176739"),
        vector("-0.09982823575438 0.04532428877151 -0.18020607188040"),
        vector("-0.00568686557769 0.01136995816040 -0.17621875801013"),
        vector("0.01549966667148 -0.12916797411967 -0.17665829607671"),
        vector("0.08919125671103 0.07366348889422 -0.17954722099983"),
    ),
}

S4 = S**4
UNIT = 10**9  # interpolation parameters t use units 1/UNIT
START = -11000
STOP = UNIT
SHIELD = S // 8
TAGS = ("split", "x", "y", "z", "adj_x", "adj_y", "adj_z", "shield", "unique")


def check(ok, reason):
    if not ok:
        raise ValueError(reason)


def charges(t):
    check(START <= t <= STOP and type(t) is int, "outside parameter range")
    check(all((S-q)*t % UNIT == 0 for q in Q), "inexact charge")
    return tuple(q + (S-q)*t//UNIT for q in Q)


def dot(x, y):
    return x[0]*y[0] + x[1]*y[1] + x[2]*y[2]


def cross(x, y):
    return (x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0])


def norm(x):
    return abs(x[0]) + abs(x[1]) + abs(x[2])


def adjugate(J):
    # Every matrix here is symmetric.
    return [cross(J[i-2], J[i-1]) for i in AXES]


def geometry():
    """Common compact domain for the entire path, including its endpoints."""
    check(max(abs(z) for a in A for z in a) < S, "sites outside cube")
    sep = 3*S//4
    for a, b in combinations(A, 2):
        check(sum((x-y)**2 for x, y in zip(a, b)) >= sep**2, "site separation")
    for t in (START, STOP):
        q = charges(t)
        for w in q:
            check(w > 0 and w*(sep-SHIELD)**2 > (sum(q)-w)*SHIELD**2, "dominance")
    edges = [tuple(b-a for a, b in zip(A[0], p)) for p in A[1:]]
    det = dot(edges[0], cross(*edges[1:]))
    check(det != 0, "flat simplex")
    return dict(oriented_six_volume=str(Fraction(det, S**3)),
                common_shield=str(Fraction(SHIELD, S)), separation_lower="3/4")


def jet(p, h, q):
    """Centre values F, J with component errors ef, ej and a curvature bound L.

    Units are S^-4 for the field, S^-3 for the Jacobian, S^-1 for L.
    L/S >= sum q_real / min_box(distance)^4. A box touching a pole splits.
    """
    u, v, w = p
    f = g = k = a = b = c = d = e = j = ef = ej = L = 0
    for (i, l, n), weight in zip(A, q, strict=True):
        x, y, z = u-i, v-l, w-n
        X, Y, Z = abs(x), abs(y), abs(z)
        m = max(X-h, 0)**2 + max(Y-h, 0)**2 + max(Z-h, 0)**2
        if m == 0:
            return None
        s = x*x + y*y + z*z
        r = isqrt(s)
        L += weight*S4//(m*m) + 1
        # B <= S*q_real / distance^5 < (B+1)*(r+1)/r <= B+err.
        B = weight*S4*S//(s*s*(r+1))
        err = B//r + 2
        ej += 2*s*err
        ef += max(X, Y, Z)*s*err
        t = s*B
        f += x*t
        g += y*t
        k += z*t
        a += t-3*x*x*B
        d += t-3*y*y*B
        j += t-3*z*z*B
        b -= 3*x*y*B
        c -= 3*x*z*B
        e -= 3*y*z*B
    return (f, g, k), ((a, b, c), (b, d, e), (c, e, j)), ef, ej, L


def remainder(h, ef, ej, L):
    return ef + 3*h*ej + 9*h*h*L*S


def exclude(p, h, q):
    """The sign of the non-zero centre projection orients each direction."""
    data = jet(p, h, q)
    if data is None:
        return 0
    F, J, ef, ej, L = data
    err = remainder(h, ef, ej, L)
    for i in AXES:
        if abs(F[i]) > err + h*norm(J[i]):
            return 1+i
    for i, row in enumerate(adjugate(J)):
        # The other two linear coefficients vanish by construction.
        if abs(dot(row, F)) > h*abs(dot(row, J[i])) + norm(row)*err:
            return 4+i
    return 0


def local(p, h, q):
    """Krawczyk map with the inverse of the scaled centre matrix."""
    F, J, ef, ej, L = jet(p, h, q)
    check(sum(J[i][i] for i in AXES) == 0, "trace")
    adj = adjugate(J)
    det = dot(adj[0], J[0])
    # Bound each row of |J^-1 F| + h ||I-J^-1 DE|| in coordinate units.
    change = 3*ej + 18*h*L*S
    image = max(abs(dot(r, F)) + norm(r)*(ef+h*change) for r in adj)
    check(2*image < h*abs(det), "failed half-cube inclusion")
    return (1 if det < 0 else 2), 1 + 10**6*image//(h*abs(det))


def in_shield(p, h):
    if h >= SHIELD:
        return False
    x, y, z = p
    return any((abs(x-i)+h)**2 + (abs(y-j)+h)**2 + (abs(z-k)+h)**2 <= SHIELD**2
               for i, j, k in A)


def traverse(classify, names):
    """Emit a preorder proof. Split closed cubes exactly, counting volume once."""
    todo = [(0, 0, 0, S, 0)]
    stream = bytearray()
    volume = deepest = 0
    while todo:
        x, y, z, h, depth = todo.pop()
        p = x, y, z
        tag = 7 if in_shield(p, h) else classify(p, h)
        stream.append(48 + tag)
        deepest = max(deepest, depth)
        if tag:
            volume += h**3
            continue
        check(h % 2 == 0, f"unresolved cube {p} at depth {depth}")
        r = h//2
        todo.extend((u, v, w, r, depth+1)
                    for u in (x-r, x+r) for v in (y-r, y+r) for w in (z-r, z+r))
    counts = Counter(stream)
    check(volume == S**3 and len(stream) == 8*counts[48]+1, "incomplete cover")
    stream.append(10)
    return dict(nodes=len(stream)-1, depth=deepest, residual=0,
                tags={names[i-48]: v for i, v in counts.items()},
                sha256=sha256(stream).hexdigest()), stream


def fixed(t):
    q, centres = charges(t), TRIALS[t]
    h0 = S//(10**7 if t == 46791 else 10**6)
    for a, b in combinations(centres, 2):
        check(max(abs(x-y) for x, y in zip(a, b)) > 2*h0, "overlapping cubes")
    indices, ppm = zip(*(local(p, h0, q) for p in centres))
    check(sum((-1)**i for i in indices) == -3, "degree")

    def classify(p, h):
        tag = exclude(p, h, q)
        if tag or h > h0:
            return tag
        if any(max(abs(x-y) for x, y in zip(p, c)) + h <= h0 for c in centres):
            return 8
        return 0

    tree, stream = traverse(classify, TAGS)
    return dict(t=str(Fraction(t, UNIT)), count=len(indices), index_DE=indices,
                degree=-3, radius=str(Fraction(h0, S)), image_ppm=ppm, tree=tree), stream


# Continuous parameter sweep. The affine parameter s runs from 0 to U,
# corresponding to START/UNIT <= t <= STOP/UNIT. Bounds enclose real s.
U = 2**50


def restrict(lo, hi, f, g, af, ag):
    """Intersect with the two affine inequalities for a projected field zero."""
    for a, b in ((f-af, g-ag), (-f-af, -g-ag)):
        # (U-s)*a + s*b <= 0. Round both endpoints outwards.
        if a > 0:
            if b > 0:
                return 1, 0
            lo = max(lo, a*U//(a-b))
        elif b > 0:
            hi = min(hi, -(a*U//(b-a)))
    return lo, hi


def centre_matrix(J, K, s):
    return tuple(tuple(a+(b-a)*s//U for a, b in zip(r, v)) for r, v in zip(J, K))


def path_box(p, h, q0, q1, patches):
    """Eliminate simultaneous E = 0 and det DE = 0 outside the fold charts."""
    left = jet(p, h, q0)
    if left is None:
        return 0
    F, J, ef, ej, L = left
    G, K, eg, ek, M = jet(p, h, q1)
    e = remainder(h, ef, ej, L)
    k = remainder(h, eg, ek, M)
    lo, hi = 0, U
    for i in AXES:
        lo, hi = restrict(lo, hi, F[i], G[i], e+h*norm(J[i]), k+h*norm(K[i]))
        if lo > hi:
            return 1
    for row in adjugate(centre_matrix(J, K, (lo+hi)//2)):
        a = norm(row)*e + h*sum(abs(dot(r, row)) for r in J)
        b = norm(row)*k + h*sum(abs(dot(r, row)) for r in K)
        lo, hi = restrict(lo, hi, dot(row, F), dot(row, G), a, b)
        if lo > hi:
            return 2
    if h <= 3*S//10**6:
        for l, r in patches:
            if l[3] <= lo <= hi <= r[3] and all(l[i]+h <= p[i] <= r[i]-h for i in AXES):
                return 4

    # Every surviving parameter is within ceil((hi-lo)/2) of the midpoint.
    # The extra 3 covers rounding the three entries of a row down.
    C = centre_matrix(J, K, (lo+hi)//2)
    check(M >= L, "non-monotone curvature bound")
    err = 3*max(ej, ek) + 3 + 18*h*S*(L+(M-L)*hi//U+1)
    spread = max(sum(abs(a-b) for a, b in zip(r, s)) for r, s in zip(J, K))
    err += spread*((hi-lo+1)//2)//U + 1
    adj = adjugate(C)
    if abs(dot(adj[0], C[0])) > max(map(norm, adj))*err:
        return 3
    return 0


def sweep(folds):
    check(A == tuple(tuple(i*(S//100000) for i in p) for p in folds["SITES"])
          and Q == tuple(i*(S//100000) for i in folds["CHARGES"]), "fold data")

    def convert(v):
        return (*map(scaled, v[:3]), (v[3]*UNIT-START)*U/(STOP-START))

    patches = [(convert(l), convert(r)) for l, r in folds["patches"]()]
    q0, q1 = charges(START), charges(STOP)
    names = ("split", "coordinate", "adjugate", "regular", "chart", "", "", "shield")
    tree, _ = traverse(lambda p, h: path_box(p, h, q0, q1, patches), names)
    return dict(t=[str(Fraction(v, UNIT)) for v in (START, STOP)],
                tree=tree, folds=folds["audit"]())


def regular():
    """One additional control with regular sites (±1,±1,±1), product +1.

    See the two multiplicity cases in the proof. Interpolate the cleared
    identities by checking more points than their degrees.
    """
    sites = ((1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1))
    for i in AXES:
        check(sum(a[i] for a in sites) == 0, "regular field")
        for j in AXES:
            check(sum(int(i == j)-a[i]*a[j] for a in sites) == 0, "regular Hessian")
    for t in range(9):
        two = (1+t)**2*(3-2*t+t*t)**3 - (1-t)**2*(3+2*t+t*t)**3
        check(two == 8*t**3*(7-2*t*t-t**4), "two pairs")
        one = 27*(1+3*t)**2*(1-t)**4 - (3*t*t+2*t+3)**3
        check(one == t*t*(-360-224*t+720*t*t-864*t**3+216*t**4), "one versus three")
        a, b = 3*t-1, 3*t+3
        quartic = -360*b**4-224*a*b**3+720*a*a*b*b-864*a**3*b+216*a**4
        check(quartic == -13824*(1+12*t+12*t*t+8*t**3+3*t**4), "quartic")
    return dict(count=1, nullity=3, index_DE=None)


def traps():
    """Only this diagnostic uses hardware floats. It cannot accept any leaf."""
    check(sys.float_info.mant_dig == 53 and sys.float_info.radix == 2, "need binary64")
    # Near centre 10, two distinct rational points share all three binary64
    # coordinates. The exact projected field has opposite signs there.
    x = -883863022659482504037699002
    y = 6153125390409491158115485553
    z = 4310218802910433584121237290
    reports = []
    for sign in (-1, 1):
        p = (x+sign*10**6, y, z)
        check(max(abs(a-b) for a, b in zip(p, CENTRES[10])) < S//10**6, "saddle location")
        F, _, ef, _, _ = jet(p, 0, Q)
        gap = sign*F[0] - ef
        check(gap*10**25 > 3*S4, "exact saddle sign")
        check(p[0]/S == x/S, "distinct binary64 values")
        value = 0.0
        for a, q in zip(A, Q):
            u, v, w = (i/S-j/S for i, j in zip(p, a))
            s = u*u + v*v + w*w
            value += (q/S)*u/(s*sqrt(s))
        check(value == 0, "expected cancellation")
        reports.append(dict(point=[str(Fraction(v, S)) for v in p], sign_Ex=sign, naive_Ex=value.hex()))

    delta = Fraction(1, 10**155)
    right = Fraction(A[3][0], S)
    check(all(a[0] <= A[3][0] for a in A) and
          Fraction(Q[3], S)/delta**2 > 2**1024, "charge sign or overflow")
    check(float(right+delta) == float(right) and float(delta)**3 == 0, "charge rounding")
    check(float(1+Fraction(1, 2**54)) == 1, "unit cross midpoint")
    return dict(saddle=reports, abs_Ex_lower="3e-25", charge_offset="1e-155",
                charge_Ex_lower="2^1024", unit_cross_offset="2^-54")


def audit():
    here = Path(__file__).resolve().parent
    domain = geometry()
    results = []
    for t in TRIALS:
        row, stream = fixed(t)
        if t == 0:
            check(stream == (here/"eleven.oct").read_bytes(), "stale octree")
        results.append(row)
    parity = runpy.run_path(str(here/"checks.py"))
    check(Q == tuple(i*(S//10**5) for i in parity["Q"]) and
          A == tuple(tuple(i*(S//10**5) for i in p) for p in parity["A"]) and
          CENTRES == tuple(tuple(i*(S//10**10) for i in p) for p in parity["CENTRES"]),
          "fixed-point inputs disagree")
    report = parity["audit"]()
    check(results[0]["index_DE"] == tuple(r[0] for r in report["roots_index_and_row_ppm"]),
          "independent inertia checks disagree")
    path = sweep(runpy.run_path(str(here/"folds.py")))
    # Check that all counts agree with the directions of all folds.
    for row in results:
        t = Fraction(row["t"])
        count = results[0]["count"]
        for fold in path["folds"]:
            lo, hi = map(Fraction, fold["fold_t"])
            check(Fraction(path["t"][0]) < lo < hi < 1 and not lo <= t <= hi, "fold range")
            if t < lo < 0:
                count -= 2*fold["curvature_sign"]
            if 0 < hi < t:
                count += 2*fold["curvature_sign"]
        check(count == row["count"], "fold count mismatch")
    below = max(Fraction(c["fold_t"][1]) for c in path["folds"] if Fraction(c["fold_t"][1]) < 0)
    above = min(Fraction(c["fold_t"][0]) for c in path["folds"] if Fraction(c["fold_t"][0]) > 0)
    path["certified_open_stability_interval"] = [str(below), str(above)]
    path["symmetric_radius_lower"] = str(min(-below, above))
    return dict(domain=domain, fixed=results, path=path, regular=regular(),
                binary64=traps(), fixed_point_checks=report)


if __name__ == "__main__":
    if sys.argv[1:] == ["--tree"]:
        geometry()
        sys.stdout.buffer.write(fixed(0)[1])
    elif len(sys.argv) == 1:
        print(json.dumps(audit(), indent=2, sort_keys=True))
    else:
        raise SystemExit("usage: cover.py [--tree]")

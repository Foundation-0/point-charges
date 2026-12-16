#!/usr/bin/env python3
import json
from fractions import Fraction
from math import isqrt

CHECKS = 0
FAILURES = 0
FAILED_LABELS = []


def check(cond, label):
    global CHECKS, FAILURES
    CHECKS += 1
    if not cond:
        FAILURES += 1
        FAILED_LABELS.append(label)
    return bool(cond)

# ---------------- exact rational interval arithmetic ----------------
# Interval = (lo, hi) pair of Fractions with lo <= hi.
def ipt(x):
    v = Fraction(x)
    return (v, v)


def iadd(a, b):
    return (a[0] + b[0], a[1] + b[1])


def isub(a, b):
    return (a[0] - b[1], a[1] - b[0])


def imul(a, b):
    p = (a[0] * b[0], a[0] * b[1], a[1] * b[0], a[1] * b[1])
    return (min(p), max(p))


def isquare(a):
    if a[0] <= 0 <= a[1]:
        return (Fraction(0), max(a[0] * a[0], a[1] * a[1]))
    p = (a[0] * a[0], a[1] * a[1])
    return (min(p), max(p))


def iscale(a, c):
    c = Fraction(c)
    if c >= 0:
        return (a[0] * c, a[1] * c)
    return (a[1] * c, a[0] * c)


SCALE = 10 ** 15
SCALE2 = SCALE * SCALE


def isqrt_iv(a):
    # Rational enclosure of sqrt([lo,hi]) for lo >= 0, via integer isqrt.
    nlo = (a[0].numerator * SCALE2) // a[0].denominator
    nhi = (a[1].numerator * SCALE2 + a[1].denominator - 1) // a[1].denominator
    alo = isqrt(nlo)
    ahi = isqrt(nhi)
    if ahi * ahi < nhi:
        ahi += 1
    return (Fraction(alo, SCALE), Fraction(ahi, SCALE))


def ipow_neg32(s):
    # s^{-3/2} for positive interval s.
    t = isqrt_iv(s)
    t3lo = t[0] * t[0] * t[0]
    t3hi = t[1] * t[1] * t[1]
    return (Fraction(1) / t3hi, Fraction(1) / t3lo)


def ipow_neg52(s):
    t = isqrt_iv(s)
    t5lo = t[0] ** 5
    t5hi = t[1] ** 5
    return (Fraction(1) / t5hi, Fraction(1) / t5lo)


def excludes_zero(a):
    return a[0] > 0 or a[1] < 0


# ---------------- Q(sqrt(3)) exact pairs (p, q) = p + q*sqrt(3) ----------------
def q3(p, q=0):
    return (Fraction(p), Fraction(q))


def q3add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def q3mul(a, b):
    return (a[0] * b[0] + 3 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def q3scale(a, c):
    c = Fraction(c)
    return (a[0] * c, a[1] * c)


def q3neg(a):
    return (-a[0], -a[1])


SQRT3_HALF = q3(0, Fraction(1, 2))


# Five unit (equal positive) charges, triangular bipyramid in the
# (u, perp, z) frame of the vertical xz-plane through one equatorial vertex:
#   vertex V   : (u,z) = (1,0),     perp^2 offset w = 0,   multiplicity 1
#   pair E     : (u,z) = (-1/2,0),  w = 3/4,              multiplicity 2
#   axial A+/- : (u,z) = (0,+/-a),  w = 0,                multiplicity 1
# Distance squared to a charge: (u-ui)^2 + (z-zi)^2 + w  (exact polynomial).
# Field F = sum mult*(coord-coord_i) * d2^{-3/2}; F = -grad(Phi).
def plane_charges(a):
    z = Fraction(0)
    return [
        (Fraction(1), z, z, 1),
        (Fraction(-1, 2), z, Fraction(3, 4), 2),
        (z, a, z, 1),
        (z, -a, z, 1),
    ]


def field_interval(uI, zI, charges):
    fu = ipt(0)
    fv = ipt(0)
    ok = True
    for ui, zi, w, mult in charges:
        du = isub(uI, ipt(ui))
        dz = isub(zI, ipt(zi))
        d2 = iadd(iadd(isquare(du), isquare(dz)), ipt(w))
        if d2[0] <= 0:
            ok = False
            continue
        p = iscale(ipow_neg32(d2), mult)
        fu = iadd(fu, imul(du, p))
        fv = iadd(fv, imul(dz, p))
    return fu, fv, ok


def jacobian_interval(uI, zI, charges):
    J = [[ipt(0), ipt(0)], [ipt(0), ipt(0)]]
    ok = True
    for ui, zi, w, mult in charges:
        du = isub(uI, ipt(ui))
        dz = isub(zI, ipt(zi))
        d2 = iadd(iadd(isquare(du), isquare(dz)), ipt(w))
        if d2[0] <= 0:
            ok = False
            continue
        p3 = iscale(ipow_neg32(d2), mult)
        p5 = iscale(ipow_neg52(d2), mult)
        ju = isub(p3, iscale(imul(isquare(du), p5), 3))
        jv = isub(p3, iscale(imul(isquare(dz), p5), 3))
        juv = iscale(imul(du, imul(dz, p5)), -3)
        J[0][0] = iadd(J[0][0], ju)
        J[1][1] = iadd(J[1][1], jv)
        J[0][1] = iadd(J[0][1], juv)
        J[1][0] = iadd(J[1][0], juv)
    return J, ok


def det_interval(J):
    return isub(imul(J[0][0], J[1][1]), imul(J[0][1], J[1][0]))


def origin_exact(a):
    """Exact Jacobian diagonal at origin; returns (lam_perp, lam_z) Fractions."""
    ainv3 = Fraction(1) / (a * a * a)
    # J_uu(0,0): vertex (1-3) + pair 2*(1-3/4) + axial 2*a^-3
    lam_u = Fraction(-2) + 2 * Fraction(1, 4) + 2 * ainv3
    # J_vv(0,0): vertex 1 + pair 2*1 + axial 2*(a^-3 - 3*a^-3)
    lam_z = Fraction(3) - 4 * ainv3
    return lam_u, lam_z


# Polynomial dict {(i,j): coeff} for u^i z^j over Fractions.
def poly_mul(p, q):
    out = {}
    for (i1, j1), c1 in p.items():
        for (i2, j2), c2 in q.items():
            key = (i1 + i2, j1 + j2)
            out[key] = out.get(key, Fraction(0)) + c1 * c2
    return {k: v for k, v in out.items() if v != 0}


def poly_add(p, q):
    out = dict(p)
    for k, v in q.items():
        out[k] = out.get(k, Fraction(0)) + v
    return {k: v for k, v in out.items() if v != 0}


def earnshaw_check(charges, label):
    # Per charge: trace contribution =
    #   3*s^{-3/2} - 3*[(u-ui)^2+(perp-pi)^2+(z-zi)^2]*s^{-5/2},  s = d^2.
    # The bracket equals the polynomial s itself, and -3/2+1 = -5/2, so it is 0.
    for idx, (ui, zi, w, mult) in enumerate(charges):
        lin_u = {(1, 0): Fraction(1), (0, 0): -ui}
        lin_z = {(0, 1): Fraction(1), (0, 0): -zi}
        sq = poly_add(poly_add(poly_mul(lin_u, lin_u), poly_mul(lin_z, lin_z)),
                      {(0, 0): w} if w != 0 else {})
        d2poly = {(2, 0): Fraction(1), (0, 2): Fraction(1), (1, 0): -2 * ui,
                  (0, 1): -2 * zi, (0, 0): ui * ui + zi * zi + w}
        d2poly = {k: v for k, v in d2poly.items() if v != 0}
        check(sq == d2poly, label + ":charge%d_sum_of_squares_poly_eq_d2_identity" % idx)
    check(Fraction(1) + Fraction(-5, 2) == Fraction(-3, 2), label + ":exponent_identity_1_plus_minus5half_eq_minus3half")
    check(Fraction(3) - 3 == 0, label + ":trace_prefactor_3_minus_3_eq_0")


def symmetry_checks(a):
    # 3D charge list in Q(sqrt3): equatorial triangle + axial pair.
    eq = [
        (q3(1), q3(0), q3(0)),
        (q3(Fraction(-1, 2)), SQRT3_HALF, q3(0)),
        (q3(Fraction(-1, 2)), q3neg(SQRT3_HALF), q3(0)),
    ]
    axial = [(q3(0), q3(0), q3(a)), (q3(0), q3(0), q3(-a))]

    def rot120(p):
        x, y = p[0], p[1]
        nx = q3add(q3scale(x, Fraction(-1, 2)), q3neg(q3mul(SQRT3_HALF, y)))
        ny = q3add(q3mul(SQRT3_HALF, x), q3scale(y, Fraction(-1, 2)))
        return (nx, ny, p[2])

    rot1 = [rot120(p) for p in eq]
    check(sorted(rot1) == sorted(eq), "symmetry:rot120_permutes_equatorial_triangle")
    check([rot120(p) for p in axial] == axial, "symmetry:rot120_fixes_axial_charges")
    rot3 = eq
    for _ in range(3):
        rot3 = [rot120(p) for p in rot3]
    check(rot3 == eq, "symmetry:rot120_cubed_is_identity")
    # Reflection z -> -z swaps axial pair, fixes equatorial charges.
    refl = [(p[0], p[1], q3neg(p[2])) for p in eq + axial]
    check(sorted(refl) == sorted(eq + axial), "symmetry:z_reflection_permutes_charge_set")
    # Reflection y -> -y (perp reflection across each vertical plane, xz case).
    refly = [(p[0], q3neg(p[1]), p[2]) for p in eq + axial]
    check(sorted(refly) == sorted(eq + axial), "symmetry:perp_reflection_permutes_charge_set")
    # Equatorial centroid is exactly the origin (hence origin is an equilibrium).
    sx = q3(0)
    sy = q3(0)
    for p in eq:
        sx = q3add(sx, p[0])
        sy = q3add(sy, p[1])
    check(sx == q3(0) and sy == q3(0), "symmetry:equatorial_centroid_eq_origin")
    # Plane-effective charge list invariant under z -> -z (for mirror roots).
    pc = plane_charges(a)
    pc_refl = sorted((ui, -zi, w, m) for (ui, zi, w, m) in pc)
    check(pc_refl == sorted(pc), "symmetry:plane_charges_invariant_under_z_reflection")


D = 10**10
H = 5000000
# Centre numerators, number of rotations, number of z images.
MAIN = [(0, 0, 1, 1), (0, 1300466465, 1, 2), (-137005370, 0, 3, 1),
        (324870001, 1361730001, 3, 2), (1828477019, 2727484739, 3, 2)]
NULL = [(0, 0, 1, 1), (0, 10608681498, 1, 2), (-2352349796, 0, 3, 1)]


def magnitude(i):
    return max(map(abs, i))


def certify(a, spec):
    u, z, rotations, mirrors = spec
    h = Fraction(H, D)
    x, y = Fraction(u, D), Fraction(z, D)
    box = [(x-h, x+h), (y-h, y+h)]
    charges = plane_charges(a)
    f, g, ok = field_interval(ipt(x), ipt(y), charges)
    j, good = jacobian_interval(*box, charges)
    check(ok and good, "positive distances")
    transverse = ipt(0)
    roots = []
    for width in (0, h):
        for p, q, w, m in charges:
            s = iadd(iadd(isquare((x-p-width, x-p+width)),
                          isquare((y-q-width, y-q+width))), ipt(w))
            l, r = [isqrt(int(t * D**2)) for t in s]
            r += 1
            check(0 < l*l <= s[0]*D**2 <= s[1]*D**2 <= r*r, "distance bracket")
            roots.append((l, r))
            if width:
                transverse = iadd(transverse, iscale(
                    isub(ipow_neg32(s), iscale(ipow_neg52(s), 3*w)), m))
    det = det_interval(j)
    check(excludes_zero(det) and excludes_zero(transverse), "full rank")
    index = 1 if imul(det, transverse)[0] > 0 else -1
    b, c, e = [(i[0]+i[1])/2 for i in (j[0][0], j[0][1], j[1][1])]
    pre = [round(t*10**8/(b*e-c*c)) for t in (e, -c, b)]
    if u == 0:
        pre[1] = 0
    check(pre[0]*pre[2] != pre[1]**2, "invertible preconditioner")
    margins = []
    for k, (p, q) in enumerate((pre[:2], pre[1:])):
        def row(v, w):
            return iadd(iscale(v, p), iscale(w, q))
        diag = row(j[0][k], j[1][k])
        cross = row(j[0][1-k], j[1][1-k])
        margin = h*(diag[0]-magnitude(cross))-magnitude(row(f, g))
        check(margin > 0, "strict opposite face signs")
        margins.append(margin)
    return box, index, pre, roots, margins


def study(a, specs, expected):
    symmetry_checks(a)
    earnshaw_check(plane_charges(a), str(a))
    sites = [(2*D, 0, 0), (-D, D, 0), (-D, -D, 0),
             (0, 0, 2*a*D), (0, 0, -2*a*D)]
    boxes, data = [], []
    degree = 0
    for spec in specs:
        check(spec[2:] == (3 if spec[0] else 1, 2 if spec[1] else 1), "orbit size")
        u, z, n, m = spec
        box, index, pre, roots, margins = certify(a, spec)
        degree += index*n*m
        data.append(dict(box=[[str(t) for t in i] for i in box], index=index,
                         multiplicity=n*m, preconditioner=pre, distances=roots,
                         face_lower_bounds=list(map(str, margins))))
        for i, j in [(2, 0), (-1, 1), (-1, -1)][:n]:
            for sign in [1, -1][:m]:
                center = i*u, j*u, 2*sign*z
                for old in boxes:
                    check(any(abs(t-s) > 4*H for t, s in zip(center, old)), "separation")
                for site in sites:
                    check(sum(w*max(0, abs(t-s)-2*H)**2
                              for t, s, w in zip(center, site, (1, 3, 1))) > 0, "charge")
                boxes.append(center)
    ju, jz = origin_exact(a)
    check(ju < 0 < jz and 2*ju+jz == 0, "origin saddle")
    check(len(boxes) == expected and degree == 1-5, "count and degree")
    return dict(a=str(a), origin_Juu=str(ju), origin_Jvv=str(jz), degree=degree,
                count=len(boxes), representatives=data)


def main():
    a = Fraction(28, 25)
    check(origin_exact(a) == (Fraction(-839, 10976), Fraction(839, 5488)), "origin")
    check(origin_exact(Fraction(2)) == (Fraction(-5, 4), Fraction(5, 2)), "control")
    check(3*a**3 > 4, "threshold")
    result = dict(main=study(a, MAIN, 18), matched_null=study(Fraction(2), NULL, 6))
    check(18 > (5-1)**2 > 6 and 18-6 == 12, "gap")
    if FAILURES:
        raise SystemExit(FAILED_LABELS)
    print(json.dumps(dict(result, checks=CHECKS, failures=FAILURES, scale=D),
                     sort_keys=True, indent=2))


if __name__ == "__main__":
    main()

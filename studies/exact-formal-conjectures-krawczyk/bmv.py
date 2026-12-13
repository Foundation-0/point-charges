"""Exact certificates for Problem 40. See BMV.md for the analytic bounds."""

from fractions import Fraction as Q
from math import comb, factorial
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from bmv_replay import CASES, diagonal, evaluate, power, replay, sample, times, trace
from dyadic import S
from gaussian import psd
from log_exp import logarithmic_trace


# Count -> (score checksum, singular minimum, positive definite minimum).
SCANS = {
    2400: (54858571691324288, (Q(61768, 61745), 1585), (Q(55942391, 55938390), 1609)),
    240000: (16473393991272905961, (Q(481038115469, 481036921799), 20389),
             (Q(1217629319873, 1217627144888), 62397)),
}


def require(ok, message):
    if not ok:
        raise ValueError(message)


def interpolate(values):
    """Recover the monomial coefficients of an integer polynomial at 0,1,..."""
    coeffs = [0]*len(values)
    basis = [1]
    for i in range(len(values)):
        scale, rem = divmod(values[0], factorial(i))
        require(rem == 0, "nonintegral Newton coefficient")
        for j, factor in enumerate(basis):
            coeffs[j] += factor * scale
        basis = [x-i*y for x, y in zip([0]+basis, basis+[0])]
        values = [b-a for a, b in zip(values, values[1:])]
    return coeffs


def check_pair(u, v, n, k):
    """Interpolate tr((A+xB)^m) independently of the word recurrence."""
    q = max(2, k)
    a = diagonal([x**q for x in u])
    b = power(v, q//k)
    require(psd(a), "singular A")
    definite = psd(b)
    m = n+k
    values = []
    for t in range(m+1):
        pencil = [[(x+t*r, y+t*s) for (x, y), (r, s) in zip(left, right)]
                  for left, right in zip(a, b)]
        values.append(trace(power(pencil, m)))
    coeffs = interpolate(values)
    require(all(c >= 0 for c in coeffs), "negative BMV coefficient")
    target = trace(power(times(v, diagonal([x**n for x in u])), q))
    return coeffs[k], target, definite


def box_error():
    # Independent changes of size eps to the real and imaginary coordinates
    # of Hermitian U and rectangular G, and to the nonnegative shift.
    eps = Q(1, 2**64)
    du = dg = 10*eps
    dv = (14 + dg)*dg + eps
    require(du < 1 and dv <= 142*eps, "parameter bound")
    # Both trace expressions contain nq <= 16 factors U and q <= 4 factors V.
    err = 5*((4+du)**16 * (41+142*eps)**4 - 4**16 * 41**4)
    require(err < Q(1, 4), "box too wide")


def certify(row):
    d, n, k, h, s, trial, c, target = row
    require(CASES[trial % len(CASES)] == (d, n, k, h, s), "wrong stratum")
    u, g, v = sample(trial)
    require(min(u) >= 1 and max(u) <= 4 and u[0] != u[1], "diagonal")
    require(sum(x*x+y*y for r in g for x, y in r) <= 40, "Gram norm")
    require(v[0][1] != (0, 0) and bool(v[0][1][1]) == bool(h), "mixing")
    require(check_pair(u, v, n, k) == (c, target, bool(s)), "witness mismatch")
    p = Q(c, comb(n+k, k))
    require(target > 0 and p-target >= 6, f"small margin at trial {trial}")
    return p/target, trial


def audit(rows):
    count, checksum = next(rows)
    require(len(CASES) <= count <= 100_000_000 and 0 <= checksum < 2**64,
            "bad scan header")
    best = {0: [], 1: []}
    records = list(rows)
    for case, row in zip(CASES, records, strict=True):
        require(row[:5] == case and 0 <= row[5] < count, "bad trial")
        best[row[4]].append(certify(row))
    if count in SCANS:
        require((checksum, min(best[0]), min(best[1])) == SCANS[count],
                "scan differs from recorded results")
    for s, scores in best.items():
        ratio, trial = min(scores)
        print(f"BMV trials={count} shift={s} min p/T={ratio} trial={trial}")
    near_singular(records)
    refined_minimum(count, records)
    box_error()
    print(f"BMV {len(CASES)} boxes radius=2^-64 p-T>11/2")


def near_singular(records):
    """Rescore every singular winner with a positive shift of 2^-64."""
    den = 2**64
    scores = []
    for _, n, k, _, shift, trial, _, _ in records:
        if shift:
            continue
        u, _, v = sample(trial)
        # Both p and T scale by den^q, so the ratio needs no correction.
        lifted = [[(x*den + (i == j), y*den) for j, (x, y) in enumerate(row)]
                  for i, row in enumerate(v)]
        c, target, definite = check_pair(u, lifted, n, k)
        factor = comb(n+k, k)
        require(definite and c > factor*target > 0, "near-singular winner")
        scores.append((Q(c, factor*target), trial))
    score, trial = min(scores)
    print(f"BMV {len(scores)} shifts to 2^-64 min p/T={score} trial={trial}")


def ratio(trial):
    _, n, k, _, shift = CASES[trial % len(CASES)]
    require(shift == 1, "log at a singular pair")
    u, _, v = sample(trial)
    c, target, definite = check_pair(u, v, n, k)
    require(definite, "expected PD pair")
    q = max(k, 2)
    require(q*(n+1) <= 20, "exponential norm bound")
    e = logarithmic_trace(u, v, n, q)
    p = Q(c, comb(n+k, k))
    require(0 < e.lo <= e.hi < target*S <= p*S, "ratio enclosure failed")
    return p*S/e.hi, p*S/e.lo


def refined_minimum(count, records):
    values = []
    for _, _, _, _, s, trial, _, _ in records:
        if s:
            lo, hi = ratio(trial)
            require(hi-lo < Q(1, 10**14), "wide enclosure")
            values.append((lo, hi, trial))
    # Given verified p/T minima in each stratum, only strata with p/T at
    # most the incumbent upper bound can contain a better p/E. Inspect
    # every such trial, including ties, without rounding the comparison.
    cutoff = min(hi for _, hi, _ in values)
    rivals = 0
    for i, (_, n, k, _, s, winner, c, target) in enumerate(records):
        factor = comb(n+k, k)
        if not s or Q(c, factor*target) > cutoff:
            continue
        for trial in range(i, count, len(CASES)):
            if trial == winner:
                continue
            x, y = evaluate(trial)
            if Q(x, factor*y) <= cutoff:
                lo, hi = ratio(trial)
                values.append((lo, hi, trial))
                rivals += 1
    scale_out = 10**14
    lo = min(x for x, _, _ in values)
    hi, trial = min((y, t) for _, y, t in values)
    require(hi-lo < Q(1, scale_out), "minimum too wide")
    print(f"BMV trials={count} PD winners={len(values)-rivals} extra contenders={rivals}"
          f" min p/E in [{lo*scale_out//1},{-(-hi*scale_out//1)}]/{scale_out}"
          f" upper witness={trial}")


def positive_unit(coeffs):
    # On [0,1] every negative term is bounded below by its coefficient.
    require(coeffs[0] + sum(min(x, 0) for x in coeffs[1:]) > 0,
            "unit interval bound failed")


def boundary():
    # d=2. The scalar third block in d=3 adds the same term to p and T.
    # Degree bounds are 2q in t and q in s because both expressions have q V's.
    for m in range(3, 9):
        for k in range(1, m//2+1):
            n, q = m-k, max(2, k)
            columns = []
            for t in range(2*q+1):
                vals = []
                for s in range(q+1):
                    v = [[(1+s, 0), (0, -t)], [(0, t), (t*t+s, 0)]]
                    c, target, definite = check_pair([1, 2], v, n, k)
                    require(definite == (s > 0), "boundary rank")
                    vals.append(c - comb(m, k)*target)
                columns.append(interpolate(vals))
            coeffs = [interpolate(row) for row in zip(*columns)]
            require(all(x >= 0 for row in coeffs for x in row)
                    and coeffs[0][2] > 0, "boundary coefficient sign")

    # The d=3 family at t=1, n=k=4. The common third axis gives
    # 70 E >= H(s) = 70 * 4^16 * (2+s)^4 for s>0.
    pairs = [check_pair([1, 2], [[(1+s, 0), (0, -1)], [(0, 1), (1+s, 0)]], 4, 4)
             for s in range(5)]
    c2 = interpolate([c for c, _, _ in pairs])
    t2 = interpolate([t for _, t, _ in pairs])
    require(c2 == [17783170, 41838440, 39269580, 18350360, 4587590]
            and t2 == [83521, 297092, 410694, 262148, 65537], "block polynomials")
    h = [70 * 4**16 * comb(4, i) * 2**(4-i) for i in range(5)]
    positive_unit([10**6*(c-70*t) - (z+70*t) for c, t, z in zip(c2, t2, h)])
    positive_unit([z - 150000*c for c, z in zip(c2, h)])
    # Verify the explicit near-singular pair after clearing B's denominator.
    den = 2**64
    v = [[(den+1, 0), (0, -den), (0, 0)],
         [(0, den), (den+1, 0), (0, 0)],
         [(0, 0), (0, 0), (2*den+1, 0)]]
    # At binary64 precision both diagonal entries 1+1/den round to one.
    require(Q(1, den) < Q(1, 2**53) and not psd([[(1, 0), (0, -1)], [(0, 1), (1, 0)]]),
            "rounded block should be singular")
    c, target, definite = check_pair([1, 2, 4], v, 4, 4)
    require(definite and c > 70*target, "near-singular sign")
    require(c == sum((x+z)*den**(4-i) for i, (x, z) in enumerate(zip(c2, h))),
            "near-singular coefficient")
    print("BMV d=2,3 boundary verified, d=3 t=1 0<s<=1 1+1/1000000<p44/E<1+1/150000")


def negative_controls():
    zero, one = (0, 0), (1, 0)
    # On a commuting pair the logarithmic trace reduces to a scalar sum.
    e = logarithmic_trace([1, 4], diagonal([3, 2]), 3, 2)
    exact = (3**2 + 4**6 * 2**2)*S
    require(e.lo <= exact <= e.hi and (e.hi-e.lo)*10**14 < S, "commuting control")
    for bad in (lambda: ratio(0),
                lambda: psd([[zero, zero], [zero, (-1, 0)]]),
                lambda: psd([[one, one], [zero, one]]),
                lambda: positive_unit([1, -2, 0]),
                lambda: certify((*CASES[0], 0, 0, 1))):
        try:
            bad()
        except ValueError:
            continue
        raise ArithmeticError("accepted invalid BMV control")


if __name__ == "__main__":
    negative_controls()
    if len(sys.argv) == 1:
        audit(replay(2400))
    elif len(sys.argv) == 2:
        with Path(sys.argv[1]).open(encoding="ascii") as source:
            audit(tuple(map(int, line.split())) for line in source)
    else:
        raise SystemExit("expected an optional scan file")
    boundary()
    # Link the long-run extrema to t=1 in the boundary family.
    for s, trial, c, target in [(1, 62397, 24352586397460, 347893469968),
                                (0, 20389, 4810381154690, 68719560257)]:
        certify((3, 4, 4, 1, s, trial, c, target))
        u, _, v = sample(trial)
        require(sorted(u[:2]) == [1, 2] and u[2] == 4, "boundary U")
        require([v[i][i] for i in range(3)] == [(1+s, 0), (1+s, 0), (2+s, 0)]
                and v[0][1] in ((0, -1), (0, 1)) and v[0][2] == v[1][2] == (0, 0),
                "boundary V")

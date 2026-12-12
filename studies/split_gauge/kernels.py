"""Verify signed local-square certificates and their matching cyclic duals."""

from fractions import Fraction as Q
from math import gcd
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def psd_rank(matrix):
    """Compute LDL^T and verify every reconstructed entry over Q."""
    n = len(matrix)
    lower = [[Q(i == j) for j in range(n)] for i in range(n)]
    pivots = []
    for j in range(n):
        for i in range(j, n):
            entry = matrix[i][j] - sum(
                lower[i][r] * pivots[r] * lower[j][r] for r in range(j)
            )
            if i == j:
                require(entry >= 0, "negative pivot")
                pivots.append(entry)
            elif pivots[j]:
                lower[i][j] = entry / pivots[j]
            else:
                require(entry == 0, "nonzero column at a null pivot")
    for i in range(n):
        for j in range(n):
            require(matrix[i][j] == sum(
                lower[i][r] * d * lower[j][r] for r, d in enumerate(pivots)
            ), "LDL reconstruction failed")
    return sum(d > 0 for d in pivots)


def verify_profile(weights, gap, target):
    """Prove feasibility and optimality without enumerating any grid."""
    k = len(weights)
    require(gap > 0 and min(weights) > 0 and gcd(*weights) == 1, "invalid profile")
    if not target:
        require(gap == Q(6, (k+1)*(k+2)), "incorrect threshold")
    # Direct polynomial expansion of the translated local squares.
    size = 2*(k+1)
    gram = [[Q(0)] * size for _ in range(size)]
    for shift in range(size):
        for i, wi in enumerate(weights):
            for j, wj in enumerate(weights):
                gram[(shift+i) % size][(shift+j) % size] += wi*wj
    scale = gram[0][1]
    require(scale > 0, "missing neighbour coefficient")
    z = gap * sum(weights) / k
    linear = 2*z*sum(weights) - k*z*z / gap
    dual = [[Q(0)] * size for _ in range(size)]
    for i in range(size):
        for j in range(size):
            if i == j:
                require(gram[i][j] - linear == (1-target)*scale, "wrong diagonal")
                dual[i][j] = Q(1)
            elif (i-j) % size in (1, size-1):
                require(gram[i][j] == scale, "wrong nearest-neighbour term")
                dual[i][j] = (target-1)/2
            else:
                require(gram[i][j] < scale, "disjoint coefficient has no slack")
    require(sum(map(sum, dual)) == size*target, "dual misses objective")
    require(psd_rank(dual) == size - (target == 0), "wrong cyclic rank")
    # The Schur complement controls all real window weights at once.
    defect = [[dual[i][j] - gap/k for j in range(k)] for i in range(k)]
    require(psd_rank(defect) == k-1, "wrong defect rank")
    for row in defect:
        require(sum(a*b for a, b in zip(row, weights)) == 0, "duality gap")


def verify_correction(weights, gap, target):
    """Check the sharp spectral correction at the same requested global gap."""
    k = len(weights)
    block = [[Q(1) if i == j else (target-1)/2 if abs(i-j) == 1 else Q(0)
              for j in range(k)] for i in range(k)]
    x = [w * k / (gap * sum(weights)) for w in weights]
    for row in block:
        require(sum(a*b for a, b in zip(row, x)) == 1, "incorrect normalisation")
    mass = sum(x)
    second = sum(map(sum, block))
    corrected = (k*k - second) / (k*(mass-1))
    require(0 < corrected <= gap, "invalid spectral correction")

    # Moment matrix for the support and the individual local terms.
    moment = [[mass] + [Q(1)]*k] + [[Q(1)] + row for row in block]
    require(psd_rank(moment) == k, "wrong support rank")
    # A positive measure on the two spectral endpoints represents the
    # moments of every local spectral polynomial up to degree two.
    left = k*(mass-1)/(k-corrected)
    right = mass-left
    require(min(left, right) >= 0, "negative spectral mass")
    for degree, expected in enumerate((mass, k, second)):
        require(left*corrected**degree + right*k**degree == expected,
                "spectral endpoint mismatch")

    coeff = [sum(a*b for a, b in zip(x, x[d:])) - (k-d)/(k*corrected)
             for d in range(k)]
    require(coeff[1] > max([Q(0)] + coeff[2:]), "invalid corrected residual")
    require(coeff[0] - 2*mass + k/corrected + 1 == (1-target)*coeff[1],
            "corrected diagonal mismatch")
    return corrected


def verify(lines):
    """Check the generic profiles and the six-site AKLT comparison."""
    require(len(lines) == 21, "unexpected transcript length")
    for offset, (label, target) in enumerate((("threshold", Q(0)), ("third", Q(1, 3)))):
        for n in range(3, 8):
            fields = lines[5*offset + n-3].split()
            require(len(fields) == n+3 and fields[:2] == [label, str(n)],
                    "wrong generic record")
            num, den, *weights = map(int, fields[2:])
            require(den > 0 and gcd(num, den) == 1, "noncanonical fraction")
            gap = Q(num, den)
            verify_profile(weights, gap, target)
            corrected = verify_correction(weights, gap, target)
            if target == 0:
                row = lines[10 + n-3].split()
                require(row[:2] == ["corrected", str(n)] and len(row) == n+5,
                        "wrong corrected record")
                require(row[2:4] == [str(corrected.numerator), str(corrected.denominator)],
                        "incorrect corrected threshold")

    # The upper endpoint on the six-site AKLT gap rules out 3/10
    # even in the corrected class using only this window length.
    weights = [491, 680, 729, 680, 491]
    gap, target = Q(1265, 3071), Q(3, 10)
    verify_profile(weights, gap, target)
    corrected = verify_correction(weights, gap, target)
    require(corrected == Q(14421, 35225) > Q(797, 2000), "AKLT comparison failed")


if __name__ == "__main__":
    verify(Path(__file__).with_name("search.txt").read_text(encoding="ascii").splitlines())
    print("Verified gap tradeoffs, cyclic duals and the six-site AKLT comparison.")

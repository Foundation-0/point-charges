"""Regenerate every trial with unbounded integers and exact fraction ranking."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from gaussian import ZERO, add, conj


CASES = [(d, m-k, k, h, s) for m in range(3, 9) for k in range(1, m//2 + 1)
         for s, h, d in product(range(2), range(2), range(2, 6))]


def dot(row, col):
    re = im = 0
    for (a, b), (c, d) in zip(row, col):
        re += a*c - b*d
        im += a*d + b*c
    return re, im


def times(a, b):
    cols = list(zip(*b))
    return [[dot(row, col) for col in cols] for row in a]


def diagonal(values):
    return [[(x, 0) if i == j else ZERO for j in range(len(values))]
            for i, x in enumerate(values)]


def trace(a):
    z = [row[i] for i, row in enumerate(a)]
    if sum(y for _, y in z):
        raise ArithmeticError("nonreal trace")
    return sum(x for x, _ in z)


def power(a, k):
    result = a
    for _ in range(k - 1):
        result = times(result, a)
    return result


def sample(trial):
    d, n, k, h, s = CASES[trial % len(CASES)]
    state = (trial + 1) * 2654435761 % 2**32

    def draw(m):
        nonlocal state
        state ^= (state << 13) % 2**32
        state ^= state >> 17
        state ^= (state << 5) % 2**32
        return state % m

    u = [1 + draw(4) for _ in range(d)]
    if u[0] == u[1]:
        u[1] = 1 + u[0] % 4
    g = [[(1 + draw(2) if d == 2 else 1, 0)] + [ZERO]*(d-2)]
    for _ in range(d-1):
        g.append([(draw(3)-1, draw(3)-1 if h else 0) for _ in range(d-1)])
    t = 1 + draw(2) if d == 2 else 1
    g[1][0] = (0, t) if h else (t, 0)
    v = times(g, [[conj(z) for z in col] for col in zip(*g)])
    for i in range(d):
        v[i][i] = add(v[i][i], (s, 0))
    return u, g, v


def evaluate(trial):
    d, n, k, _, _ = CASES[trial % len(CASES)]
    u, _, v = sample(trial)
    q = max(2, k)
    a = [x**q for x in u]
    b = power(v, q//k)
    uv = times(diagonal([x**n for x in u]), v)
    target = trace(power(uv, q))

    # Resolve by total degree, with j copies of B.
    sums = {0: diagonal([1]*d)}
    for length in range(1, n+k+1):
        nxt = {}
        for j in range(max(0, length-n), min(k, length)+1):
            w = times(b, sums[j-1]) if j else [[ZERO]*d]*d
            if j in sums:
                w = [[(p + r*x, t + r*y) for (p, t), (x, y) in zip(left, right)]
                     for r, left, right in zip(a, w, sums[j])]
            nxt[j] = w
        sums = nxt
    return trace(sums[k]), target


def replay(count):
    if not 1 <= count <= 100_000_000:
        raise ValueError("invalid trial count")
    best = {}
    checksum = 0
    for trial in range(count):
        case = CASES[trial % len(CASES)]
        c, target = evaluate(trial)
        if c < 0 or target <= 0:
            raise ArithmeticError(f"sign failure at trial {trial}")
        checksum = ((checksum*1000003 + c)*1000003 + target) % 2**64
        score = Q(c, target)
        if case not in best or score < best[case][0]:
            best[case] = score, trial, c, target
    yield count, checksum
    for case, (_, trial, c, target) in best.items():
        yield (*case, trial, c, target)


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit("expected a trial count")
    for line in replay(int(sys.argv[1])):
        print(*line)

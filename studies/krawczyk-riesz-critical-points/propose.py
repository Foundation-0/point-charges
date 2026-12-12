"""Convert numerical Cartesian proposals to small rational boxes for verify.py."""

import subprocess
import sys
from decimal import Decimal
from fractions import Fraction as Q
from math import isqrt
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import verify


def dot(x, y):
    return sum(a * b for a, b in zip(x, y))


def coordinates(d, xyz):
    """Pivoted Gram-Schmidt, choosing a chart pole separately for each site."""
    points = [xyz[i:i+d] for i in range(0, len(xyz), d)]
    basis, order = [], []
    scale = 1 << 100

    def residual(v):
        for e in basis:
            t = dot(v, e)
            v = [a - t * b for a, b in zip(v, e)]
        return v

    for k in range(d):
        if k:
            # Keep the same pivot on nearby symmetric configurations.
            lengths = [round(dot(v, v) * 10**10) for v in map(residual, points)]
            best = lengths.index(max(lengths))
        else:
            best = 0
        x = points.pop(best)
        order.append(x)
        v = residual(x)
        norm = Q(isqrt((dot(v, v) * scale**2) // 1), scale)
        if not norm:
            raise ValueError("no full frame")
        basis.append([Q(round(a / norm * scale), scale) for a in v])

    signs, center = [], []
    for i, x in enumerate(order + points):
        t = dot(x, basis[0])
        signs.append(1 if t >= 0 else -1)
        center.extend(dot(x, e) / (1 + abs(t)) for e in basis[1:i+1])
    return signs, center


def propose(d, s, xyz):
    # A single rational Newton correction allows narrower boxes. It may
    # be discarded or replaced without changing any verification logic.
    signs, c = coordinates(d, xyz)
    sites = verify.chart(d, signs, c, Q(0))
    g, H, _, _ = verify.derivatives(sites, s, len(c))
    C = verify.inverse(H)
    mid = [Q(x.lo + x.hi, 2 * verify.U**2) for x in g]
    refined = [round((v - dot(row, mid)) * 2**80) for v, row in zip(c, C)]
    return "".join("+" if x == 1 else "-" for x in signs), refined


def search(executable, d, n, s, starts):
    cmd = [executable, str(d), str(n), str(Decimal(s.numerator) / s.denominator), str(starts)]
    result = subprocess.run(cmd, text=True, capture_output=True)
    if result.returncode:
        sys.stderr.write(result.stderr)
        result.check_returncode()
    hits, _, rate, *_ = result.stderr.split()
    print(d, n, s, starts, hits.split("/")[0], rate, sep="\t", file=sys.stderr, flush=True)
    candidates = {}
    for line in result.stdout.splitlines():
        start, index, energy, *xyz = line.split()
        index = int(index)
        if index in (0, 1, 2):
            # Energy bins only shorten the search. Disjoint distance
            # fingerprints are required for every retained pair on replay.
            key = index, round(Q(energy) * 10**8)
            if key not in candidates:
                candidates[key] = (start, xyz)
    seen = set()
    for (index, _), (start, xyz) in sorted(candidates.items()):
        if index and index in seen:
            continue
        seen.add(index)
        signs, center = propose(d, s, list(map(Q, xyz)))
        print(d, n, s, start, index, signs, *center, flush=True)


def campaign():
    for d, counts in [(3, range(5, 21)), (4, (6, 8, 10, 12, 16)), (6, (12,))]:
        for n in counts:
            for s in range(3):
                yield d, n, Q(s), 300
    for n, s, starts in [
        (10, 8, 300), (12, 28, 700), (13, "270657/16384", 32),
        (14, "3303547/262144", 65), (15, 24, 350),
        (16, "8760139/1048576", 13), (16, "8760140/1048576", 13),
        (18, 20, 350), (19, "445702772/16777216", 179), (19, "445702773/16777216", 179)
    ]:
        yield 3, n, Q(s), starts
    yield 4, 12, Q(5), 150


if __name__ == "__main__":
    print("d\tN\ts\tstarts\tproposals\tstarts_per_CPU_second", file=sys.stderr)
    if len(sys.argv) == 2:
        for case in campaign():
            search(sys.argv[1], *case)
    elif len(sys.argv) == 6:
        search(sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), Q(sys.argv[4]), int(sys.argv[5]))
    else:
        sys.exit("usage: propose.py EXECUTABLE [d N s starts]")

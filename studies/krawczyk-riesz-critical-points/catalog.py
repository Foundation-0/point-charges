"""Replay the submitted boxes, energy gaps and two parameter continuations."""

import sys
from collections import Counter, defaultdict
from dataclasses import dataclass
from fractions import Fraction as Q
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import transitions
import verify as v
from verify import require

RADIUS = Q(1, 2**61)
SCALE = 10**12


@dataclass(frozen=True)
class Box:
    d: int
    n: int
    s: Q
    start: int
    index: int
    signs: tuple
    center: tuple

    @classmethod
    def parse(cls, row):
        d, n, s, start, index, signs, *nums = row.split()
        require(set(signs) <= {"+", "-"} and len(signs) == int(n), "bad sign string")
        require(int(start) >= 0 and int(index) in (0, 1, 2), "bad start or index")
        return cls(int(d), int(n), Q(s), int(start), int(index),
                   tuple(1 if c == "+" else -1 for c in signs),
                   tuple(Q(int(x), 2**80) for x in nums))

    def check(self):
        proof = v.certify(self.d, self.s, self.signs, self.center, RADIUS)
        require(proof.index == self.index, "wrong Morse index")
        return proof


def bounds(pair):
    lo, hi = pair
    return f"[{(lo*SCALE)//1},{-((-hi*SCALE)//1)}]"


def difference(a, b):
    return a[0] - b[1], a[1] - b[0]


def summarize(key, rows):
    minima = []
    counts = Counter()
    energies, trivial = [], []
    for i, (box, proof) in enumerate(rows):
        for old, other in rows[:i]:
            require(v.separated(proof.fingerprint, other.fingerprint), "unseparated roots")
            require(old.start != box.start, "repeated start")
        counts[proof.index] += 1
        if proof.index == 0:
            minima.append(proof.energy)
        if proof.asymmetric:
            trivial.append(str(box.start))
        energies.append(f"{box.start}/{proof.index}{bounds(proof.energy)}")
    gaps = []
    for left, right in zip(minima, minima[1:]):
        gap = difference(right, left)
        require(gap[0] > 0, "minima not strictly ordered")
        gaps.append(bounds(gap))
    fields = [*key, counts[0], counts[1], counts[2], " ".join(trivial) or "-",
              " ".join(gaps) or "-", " ".join(energies)]
    return "\t".join(map(str, fields))


def continue_minimum(left, right):
    """One box covering both endpoint boxes and all intermediate exponents."""
    radius = Q(1, 2**23)
    require(left.d == right.d == 3 and left.signs == right.signs
            and left.index == right.index == 0, "different charts or indices")
    require(all(abs(x-y) + RADIUS < radius for x, y in zip(left.center, right.center)),
            "endpoint outside continuation box")
    lo, hi = left.s, right.s
    require(0 < lo < hi, "bad parameter order")
    n = len(right.center)
    sites = v.chart(3, right.signs, right.center, radius)
    _, H, _, distances = v.derivatives(sites, lo, n, upper=hi)

    # At the centre, sum the gradient derivatives before multiplying by
    # [0, hi-lo]. This retains cancellation in the common s parameter.
    point = v.chart(3, right.signs, right.center, Q(0))
    g0 = v.derivatives(point, lo, n, full=False)[0]
    dg = v.derivatives(point, lo, n, full=False, upper=hi, gradient_slope=True)[0]
    ds = v.Interval.enclose(0, hi-lo)
    g = [a + ds*b for a, b in zip(g0, dg)]
    norm = v.krawczyk(v.inverse(H), g, H, radius)

    # On a stationary branch, the total energy derivative equals its
    # explicit partial derivative in s. This uses the unscaled energy.
    slope = sum((-v.HALF * v.log_interval(r) * v.pair_energy(r, lo, hi)[0]
                 for r in distances), v.ZERO)
    return v.fingerprint(distances), slope, norm, v.asymmetric(distances, sites, 3)


def reversal(groups, n, k, grid, starts):
    lo, hi = Q(k, grid), Q(k+1, grid)
    branches = []
    gaps = []
    for s in (lo, hi):
        by_start = {box.start: (box, proof) for box, proof in groups[3, n, s]}
        a, b = (by_start[start] for start in starts)
        branches.append((a[0], b[0]))
        gaps.append(difference(a[1].energy, b[1].energy))
    require(gaps[0][1] < 0 < gaps[1][0], "no reversal")
    a, b = [continue_minimum(left, right) for left, right in zip(*branches)]
    require(v.separated(a[0], b[0]), "branches could be congruent")
    slope = a[1] - b[1]
    require(slope.lo > 0, "slope not separated")
    require(n != 19 or b[3], "lost asymmetry on the 19-point branch")
    norm = max(a[2], b[2])
    norm_bound = -((-norm*1000) // 1)
    return (f"N={n} starts {starts} on [{lo}, {hi}]   gap x 10^12 "
            f"{bounds(gaps[0])} to {bounds(gaps[1])}   "
            f"slope x 10^12 {bounds(slope.bounds())}   norm <= {norm_bound}/1000")


def replay(lines):
    groups = defaultdict(list)
    for line in lines:
        box = Box.parse(line)
        groups[box.d, box.n, box.s].append((box, box.check()))
    require(groups, "empty catalogue")
    report = ["d\tN\ts\tmin\tindex1\tindex2\ttrivial_starts\tadjacent_gaps_x_1e12"
              "\tstart/index_energy_x_1e12"]
    for key, rows in sorted(groups.items()):
        report.append(summarize(key, rows))
    return groups, "\n".join(report) + "\n"


def check():
    groups, report = replay((HERE / "boxes.txt").read_text().splitlines())
    require(report == (HERE / "catalog.tsv").read_text(), "catalogue mismatch")
    counts = Counter(p.index for rows in groups.values() for _, p in rows)
    norm = max(p.norm for rows in groups.values() for _, p in rows)
    require(norm < Q(1, 10**8), "weak contraction")
    print(f"{len(groups)} problems, {sum(counts.values())} boxes, "
          f"indices {dict(sorted(counts.items()))}, max row norm < 10^-8")
    print(reversal(groups, 16, 8760139, 2**20, (4, 12)))
    print(reversal(groups, 19, 445702772, 2**24, (178, 34)))
    print(transitions.run())


if __name__ == "__main__":
    if len(sys.argv) == 1:
        check()
    elif len(sys.argv) == 2:
        print(replay(Path(sys.argv[1]).read_text().splitlines())[1], end="")
    else:
        sys.exit("usage: catalog.py [box-file]")

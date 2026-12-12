"""Exact diagonalisation of a Y star and a sector sum on a honeycomb torus."""

from collections import Counter
from fractions import Fraction as Q
from itertools import combinations, product


def require(condition, message):
    if not condition:
        raise ValueError(message)


def tensor(a, b):
    return [[x * y for x in r for y in s] for r in a for s in b]


def unit(n):
    return [[Q(i == j) for j in range(n)] for i in range(n)]


def add(a, b, coefficient=Q(1)):
    return [[x + coefficient * y for x, y in zip(r, s, strict=True)]
            for r, s in zip(a, b, strict=True)]


def multiply(a, b):
    columns = list(zip(*b, strict=True))
    return [[sum((x*y for x, y in zip(r, col, strict=True) if x and y), Q(0))
             for col in columns] for r in a]


def edge(i):
    # The three central vectors are permutations of (1, -1, -1, 0).
    u = [1 if j == i else -1 for j in range(3)] + [0]
    p = [[Q(x*y, 3) for y in u] for x in u]
    for j in range(3):
        p = tensor(p, [[Q(0), Q(0)], [Q(0), Q(1)]] if j == i else unit(2))
    require(p == [list(col) for col in zip(*p, strict=True)], "asymmetric edge")
    require(multiply(p, p) == p, "edge not idempotent")
    return p


def diagonalise(h, multiplicities):
    """Reconstruct the spectral projectors by Lagrange interpolation."""
    identity = unit(len(h))
    total = add(h, h, -1)
    for eigenvalue, rank in multiplicities.items():
        projection = identity
        scale = Q(1)
        for root in multiplicities:
            if root != eigenvalue:
                projection = multiply(projection, add(h, identity, -root))
                scale /= eigenvalue - root
        projection = [[scale * x for x in row] for row in projection]
        require(multiply(h, projection) == [[eigenvalue * x for x in row]
                                            for row in projection], "eigenspace")
        require(sum(r[i] for i, r in enumerate(projection)) == rank, "rank")
        total = add(total, projection)
    require(total == identity, "incomplete spectrum")


def torus(h):
    # Extract all eight conditional star Hamiltonians in the leaf Z basis.
    blocks = [{Q(0): 4}, {Q(0): 3, Q(1): 1},
              {Q(0): 2, Q(2, 3): 1, Q(4, 3): 1},
              {Q(0): 1, Q(1, 3): 1, Q(4, 3): 2}]
    require(all(not x for i, row in enumerate(h) for j, x in enumerate(row)
                if i % 8 != j % 8), "leaf control")
    for mask in range(8):
        block = [[h[8*i + mask][8*j + mask] for j in range(4)] for i in range(4)]
        diagonalise(block, blocks[mask.bit_count()])

    # Four sites per sublattice with coordinates in (Z/2)^2.
    cells = list(product(range(2), repeat=2))
    spectrum = Counter()
    for bits in product(range(2), repeat=4):
        active = dict(zip(cells, bits, strict=True))
        sector = Counter({Q(0): 1})
        for x, y in cells:
            count = active[x, y] + active[1-x, y] + active[x, 1-y]
            combined = Counter()
            for e, d in sector.items():
                for f, rank in blocks[count].items():
                    combined[e+f] += d * rank
            sector = combined
        spectrum.update(sector)
    require(sum(spectrum.values()) == 4096 and spectrum[0] > 0, "dimension or kernel")
    require((min(x for x in spectrum if x), max(spectrum)) == (Q(1, 3), Q(16, 3)),
            "torus endpoints")
    print(f"4096 states, honeycomb torus, gap 1/3, radius 16/3, "
          f"kernel dimension {spectrum[0]}")


def verify():
    edges = [edge(i) for i in range(3)]
    h = add(add(*edges[:2]), edges[2])
    local = {Q(0): 24, Q(2, 3): 2, Q(1): 4, Q(4, 3): 2}
    global_ = {Q(0): 20, Q(1, 3): 1, Q(2, 3): 3, Q(1): 3, Q(4, 3): 5}
    diagonalise(h, global_)
    gap = min(x for x in local if x)
    bound = 2 * gap - 1
    require(bound == min(x for x in global_ if x), "unsaturated lower bound")
    residual = add(multiply(h, h), h, -bound)
    for p, q in combinations(edges, 2):
        require(multiply(p, q) != multiply(q, p), "commuting pair")
        pair = add(p, q)
        diagonalise(pair, local)
        residual = add(residual, add(multiply(pair, pair), pair, -gap), -1)
    require(not any(map(any, residual)), "local-to-global identity")
    print(f"32 states, noncommuting Y star, pair [{gap},{max(local)}], "
          f"global [{bound},{max(global_)}], bound attained")
    torus(h)


if __name__ == "__main__":
    verify()

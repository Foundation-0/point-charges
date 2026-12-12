"""Generate local rational factors and optimise symmetric overlapping covers."""
import json
from fractions import Fraction as F
from itertools import combinations


def complete(n, parts=1):
    return [(i, j, 1) for i, j in combinations(range(n), 2) if i // parts != j // parts]


def cycle(n):
    return [(i, (i + 1) % n, 1) for i in range(n)]


# A negative entry denotes a reversed sign on the incidence vector.
PATCHES = {
    "wedge": ([(0, 1, 1), (1, 2, 1)], 1, 3),
    "square": (cycle(4), 2, 4),
    "hexagon": (cycle(6), 1, 4),
    "row": (cycle(30), F(1, 24), 4),
    "triple": (complete(3), 3, 3),
    "tetrahedron": (complete(4), 4, 4),
    "line": (complete(10), 10, 10),
    "octahedron": (complete(6, 2), 4, 6),
    "branch": (complete(7, 2), 5, 7),
    "braid": (complete(6, 3), 3, 6),
    "frustrated": ([(i, j, F(-3, 2)) for i, j, _ in cycle(3)], F(3, 2), 6),
    "rectangle": ([(i, j, 2 if i % 2 else F(-3, 2)) for i, j, _ in cycle(4)], 3, 7),
}


def factor(matrix):
    # Sparse columns of a unit lower triangle and the diagonal pivots.
    out = []
    n = len(matrix)
    for k in range(n):
        d = matrix[k][k]
        if d < 0 or (d == 0 and any(matrix[k])):
            raise ArithmeticError("failed positive semidefinite test")
        if d == 0:
            continue
        col = [(i, matrix[i][k] / d) for i in range(k, n) if matrix[i][k]]
        for i, a in col:
            for j, b in col:
                matrix[i][j] -= a * d * b
        out.append([str(d), [[i, str(x)] for i, x in col]])
    return out


def certificate(edges, gap, radius):
    n = 1 + max(max(i, j) for i, j, _ in edges)
    lap = [[F() for _ in range(n)] for _ in range(n)]
    for i, j, weight in edges:
        lap[i][i] += abs(weight)
        lap[j][j] += abs(weight)
        lap[i][j] -= weight
        lap[j][i] -= weight
    square = [[sum(x*y for x, y in zip(u, v)) for v in lap] for u in lap]
    lower = [[a - gap*b for a, b in zip(u, v)] for u, v in zip(square, lap)]
    upper = [[radius*b - a for a, b in zip(u, v)] for u, v in zip(square, lap)]
    return [str(gap), str(radius), factor(lower), factor(upper)]


def optimise(branch, core, mode):
    # The core coefficient can be 0 or 1-2x. Interpolate both affine
    # scores on each interval and add their intersection to the endpoints.
    edges, gamma, _ = PATCHES[branch]
    inner, lower, upper = PATCHES[core]
    if mode in {"trace", "capped"}:
        upper = 2 * len(inner)
    tip = max(j for i, j, w in edges)
    outside = [(i, tip+1, w) for i, j, w in edges if j == tip]
    global_edges = edges + outside

    def scores(x, z):
        out = {}
        for e in global_edges:
            in_core = e in inner
            score = 2 + (1 + in_core) * x * (gamma - 2)
            if in_core:
                score += z * ((lower if z >= 0 else upper) - 2)
            for f in global_edges:
                if e == f or set(e[:2]).isdisjoint(f[:2]):
                    continue
                copies = int(e in edges and f in edges)
                copies += int(
                    (e in inner or e in outside) and (f in inner or f in outside))
                residual = 1 - copies*x - (z if in_core and f in inner else 0)
                score -= abs(residual)
            if in_core in out and out[in_core] != score:
                raise ArithmeticError("inconsistent edge orbit")
            out[in_core] = score
        return out[False], out[True]

    best = []
    for correct in [False, True]:
        for a in [F(0), F(1, 2)]:
            if mode == "lower" and a:
                break
            if mode == "capped" and a and not correct:
                continue
            b = a + F(1, 2)

            def value(x):
                z = (1 - 2*x) if correct else F(0)
                return (*scores(x, z), z)

            t, c, _ = value(a)
            u, d, _ = value(b)
            points = [a, b]
            if (c - t)*(d - u) < 0:
                points.append(a + (b-a)*(c-t)/(c-t-d+u))
            for x in points:
                t, c, z = value(x)
                best.append((min(t, c), x, z))
    return list(map(str, max(best, key=lambda q: (q[0], q[1], -q[2]))))


def main():
    covers = {branch: {mode: optimise(branch, core, mode)
                       for mode in ("lower", "trace", "exact")}
              for branch, core in [("tetrahedron", "triple"), ("branch", "octahedron")]}
    covers["branch"]["capped"] = optimise("branch", "octahedron", "capped")
    rows = [f'    "{k}": ' + json.dumps(certificate(*v)) for k, v in PATCHES.items()]
    text = '{\n  "covers": ' + json.dumps(covers) + ',\n  "patches": {\n'
    print(text + ",\n".join(rows) + "\n  }\n}")


if __name__ == "__main__":
    main()

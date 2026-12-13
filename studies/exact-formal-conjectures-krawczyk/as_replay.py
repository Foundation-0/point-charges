"""Independent binary64 replay of as_search.c. This does no certification."""

import math
import struct
import sys


H = math.sqrt(3) / 2
BASE = {
    "triangle": [(1, 0, 0), (-0.5, H, 0), (-0.5, -H, 0)],
    "tetrahedron": [(1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1)],
    "line": [(x, 0, 0) for x in range(5)],
    "cluster": [(0, 0, 0), (0.01, 0, 0), (1, 1, 0), (-1, 1, 0), (0, -1, 0)],
    "pyramid": [(1, 0, 0), (0, 1, 0), (-1, 0, 0), (0, -1, 0), (0, 0, 1)],
}
BASE["bipyramid"] = BASE["triangle"] + [(0, 0, 1), (0, 0, -1)]
CASES = (
    [(3, "triangle"), (4, "tetrahedron"), (5, "bipyramid")]
    + [(n, s) for s in ("line", "cluster") for n in range(3, 6)]
    + [(5, "pyramid")]
    + [(n, "rational") for n in range(3, 6)]
)
STEPS = 16


def norm2(z):
    return z.real * z.real + z.imag * z.imag


def multiply(row, a, b):
    return [a * row[0]] + [
        a * v + b * u for u, v in zip(row, row[1:])
    ] + [b * row[-1]]


def score(points):
    n = len(points)
    rows = [[1 + 0j] for _ in points]
    scale = 1.0
    for i, p in enumerate(points):
        for j in range(i + 1, n):
            x, y, z = (u - v for u, v in zip(points[j], p))
            r = math.sqrt(x*x + y*y + z*z)
            if not r:
                return math.inf
            if z <= 0:
                a, b = complex(x / (r-z), y / (r-z)), -1 + 0j
            else:
                a, b = 1 + 0j, complex(-x / (r+z), y / (r+z))
            rows[i] = multiply(rows[i], a, b)
            rows[j] = multiply(rows[j], b.conjugate(), -a.conjugate())
            scale *= norm2(a) + norm2(b)

    det = 1 + 0j
    for k in range(n):
        pivot = max(range(k, n), key=lambda i: norm2(rows[i][k]))
        rows[k], rows[pivot] = rows[pivot], rows[k]
        d = rows[k][k]
        q = norm2(d)
        if q == 0:
            return 0.0
        det *= d
        for row in rows[k+1:]:
            v = row[k] * d.conjugate()
            h = complex(v.real / q, v.imag / q)
            for j in range(k+1, n):
                row[j] -= h * rows[k][j]
    return norm2(det) / (scale * scale)


def width(shape, j):
    if shape == "line" and j:
        return 2**-7
    if shape == "cluster":
        return 2**-15 if j == 2 else 2**-8
    return 1/8


def rational(t):
    return [[(u - 1/u) / 2, 0, 0] for u in t] + [[0, 1, 0]]


def contract(p):
    origin = p[0]
    direction = [x - y for x, y in zip(p[1], origin)]
    den = 0.0
    for v in direction:
        den += v * v
    for row in p[2:]:
        # Fix the summation order across Python versions.
        a = 0.0
        for v, x, y in zip(direction, row, origin):
            a += v * (x - y)
        for j in range(3):
            projection = origin[j] + (a / den) * direction[j]
            row[j] += 0.625 * (projection - row[j])


def descend(start):
    state = start + 1

    def draw():
        nonlocal state
        state = (1664525 * state + 1013904223) & 0xffffffff
        return state >> 8

    def jitter():
        return draw() * 2**-23 - 1

    n, shape = CASES[start % len(CASES)]
    t = []
    if shape == "rational":
        t = [32*i + 8 + draw() % 16 for i in range(n-1)]
        p = rational(t)
    else:
        p = [[x + width(shape, j) * jitter() for j, x in enumerate(row)]
             for row in BASE[shape][:n]]
    best, accepted = score(p), 0
    for step in range(STEPS):
        u = t.copy()
        if t:
            if step % 2:
                i = draw() % (n - 1)
                u[i] += (1 if draw() % 2 else -1) * (u[i] // 8)
            else:
                u = [2*x + draw() % 2 for x in u]
            trial = rational(u)
        else:
            trial = [row.copy() for row in p]
            if step % 2:
                contract(trial)
            else:
                site, axis = draw() % n, draw() % 3
                trial[site][axis] += jitter() / (1 << (step // 2))
        x = score(trial)
        if x < best:
            best, p, t = x, trial, u
            accepted += 1
    return best, start, accepted, t, p


def replay(count):
    if not len(CASES) <= count <= 100_000_000:
        raise ValueError("invalid start count")
    winners = {}
    checksum = 0
    for start in range(count):
        case = CASES[start % len(CASES)]
        result = descend(start)
        if not math.isfinite(result[0]):
            raise ValueError("non-finite score")
        bits, = struct.unpack(">Q", struct.pack(">d", result[0]))
        checksum = ((checksum ^ bits) * 1099511628211) % (1 << 64)
        if case not in winners or result[0] < winners[case][0]:
            winners[case] = result
    print(f"starts={count} steps={STEPS} checksum={checksum:016x}")
    a, b = 158563.0, 158564.0
    trap = [((a*a-1)*b, 0, 0), ((b*b-1)*a, 0, 0), (0, 2*a*b, 0)]
    rounded = score(trap)
    if rounded != 1 - 2**-52:
        raise ValueError("cancellation trap did not reproduce")
    print(f"n=3 scaled-trap score={rounded.hex()} t={a:.0f},{b:.0f}")
    for (n, name), (x, start, accepted, t, p) in winners.items():
        if t:
            params = " t=" + ",".join(map(str, t))
        else:
            params = " bits=" + ",".join(
                struct.pack(">d", v).hex() for point in p for v in point)
        print(f"n={n} {name} start={start} accepted={accepted} score={x.hex()}{params}")


if __name__ == "__main__":
    if len(sys.argv) != 2:
        raise SystemExit(2)
    if score([(0, 0, z) for z in range(5)]) != 1:
        raise ValueError("pole normalisation failed")
    if abs(score(BASE["triangle"]) - 81/64) > 2**-45:
        raise ValueError("equilateral control failed")
    replay(int(sys.argv[1]))

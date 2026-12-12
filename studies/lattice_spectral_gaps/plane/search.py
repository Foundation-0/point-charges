"""Generate rational patch profiles by an exact Dirichlet solve."""
import json
import sys
from fractions import Fraction as Q
from collections import Counter
from pathlib import Path


def box(a, b, rough=False):
    for i in range(a):
        for j in range(b):
            if i+1 < a:
                yield (i, j), (i+1, j)
            if j+1 < b and (not rough or 0 < i < a-1):
                yield (i, j), (i, j+1)


def patches():
    ring = [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]
    for a, b in [(2, 2), (2, 3), (3, 3), (4, 4)]:
        yield f'box{a}x{b}', 4, list(box(a, b)), None
    for n in (2, 4, 6, 8):
        edges, labels = [], []
        for r in range(1, n//2+1):
            for pair in box(2*r+2, 2*r, True):
                e = tuple((x-r, y-r) for x, y in pair)
                if e not in edges:
                    edges.append(e)
                    labels.append(r-1)
        yield f'rough{n}', 4, edges, labels
    for z in (3, 4, 6):
        v = ring[::2] if z == 3 else (ring if z == 6 else [ring[i] for i in (0, 1, 3, 4)])
        yield f'star{z}', z, [((0, 0), x) for x in v], None
    faces = set()
    for index, (a, b) in enumerate([(0, 0), (1, 1), (-1, 2)], 1):
        cycle = [(i+a, j+b) for i, j in ring]
        faces.update(tuple(sorted(edge)) for edge in zip(cycle, cycle[1:]+cycle[:1]))
        yield f'hex{index}', 3, sorted(faces), None
    cycle = list(zip(ring, ring[1:]+ring[:1]))
    yield 'sun', 3, cycle + [(p, (2*x, 2*y)) for p in ring for x, y in [p]], None
    spokes = [((0, 0), p) for p in ring]
    yield 'triangle', 6, cycle[:1]+spokes[:2], None
    yield 'diamond', 6, cycle[:2]+spokes[:3], None
    yield 'wheel', 6, cycle+spokes, None


def solve(matrix, vector):
    rows = [r[:] + [s] for r, s in zip(matrix, vector)]
    for i, r in enumerate(rows):
        if r[i] <= 0:
            raise ValueError('positive pivot required')
        rows[i] = [x/r[i] for x in r]
        for j, row in enumerate(rows):
            if j != i:
                rows[j] = [x-row[i]*y for x, y in zip(row, rows[i])]
    return [row[-1] for row in rows]


def moment(e, f, z, triangle):
    if e == f:
        return Q(1)
    def norm(x, y):
        return x*x+y*y+(x*y if z == 6 else 0)
    if set(e) & set(f):
        (x, y), (u, v) = set(e)^set(f)
        d = norm(x-u, y-v)
        if triangle:
            return Q(13, 24)
        return 1-Q(d, 2) if z == 6 else -Q(d == 4)
    if len({(x-u, y-v) for x, y in e for u, v in f}) == 3:
        # Parallel opposite sides of an elementary rhombus.
        a, b = sorted(e)[0]
        c, d = sorted(f)[0]
        if norm(a-c, b-d) == 1:
            return Q(1, 2 if z == 4 else 4)
    return Q(0)


def optimise(name, z, edges, labels, single):
    if single:
        d = Counter(t for e in edges for t in e)
        high = max(d.values())
        mat = [[moment(e, f, z, name == 'triangle') for f in edges] for e in edges]
        t = sum(map(sum, mat))
        for a, b in edges:
            if min(d[a], d[b]) < high or min(d.values()) == high:
                yield [int(e == (a, b)) for e in edges], mat, t
    else:
        mat = [[Q(e == f) if e == f or not set(e) & set(f) else -Q(1, 2*z-2)
                for e in edges] for f in edges]
        yield labels if labels else list(range(len(edges))), mat, sum(map(sum, mat))


def best(name, z, edges, labels, single):
    candidates = []
    for groups, mat, t in optimise(name, z, edges, labels, single):
        r = max(groups)+1
        u = [Q(groups.count(i)) for i in range(r)]
        b = [[Q(0)]*r for _ in range(r)]
        for i, row in enumerate(mat):
            for j, value in enumerate(row):
                b[groups[i]][groups[j]] += value
        x = solve(b, u)
        s = sum(a*c for a, c in zip(u, x))
        candidates.append((s, t, groups, x))
    return max(candidates, key=lambda row: row[0])


def generate(path):
    data = {}
    table = []
    for name, z, edges, labels in patches():
        m = len(edges)
        needs_pairs = name.startswith('box') or name in ('triangle', 'diamond', 'wheel')
        for single in ([True, False] if needs_pairs else [False]):
            s, t, groups, x = best(name, z, edges, labels, single)
            base = name+'-pairs' if needs_pairs and not single else name
            caps = [m]
            if not single and s*t > m*m:
                caps.append(len({a for e in edges for a in e})//2)
            for radius in caps:
                tau = (m*radius-t)/(radius*s-m)
                key = base if radius == m else base+'-tight'
                table.append(' '.join(map(str, (key, m, radius, t, s, t/m, m/s, tau))))
            data[base] = [[*a, *c, i, str(x[i])] for (a, c), i in zip(edges, groups)]
    text = ',\n'.join(json.dumps(key)+': [\n  '+',\n  '.join(map(json.dumps, rows))+'\n]'
                       for key, rows in data.items())
    (path/'profiles.json').write_text('{\n'+text+'\n}\n', encoding='ascii')
    (path/'summary.txt').write_text('\n'.join(table)+'\n', encoding='ascii')


if __name__ == '__main__':
    generate(Path(sys.argv[1]))

"""Check the exported squares directly on infinite-lattice pair orbits."""
import json
import sys
from collections import defaultdict
from copy import deepcopy
from fractions import Fraction as Q
from itertools import combinations
from pathlib import Path

ROOT = Path(__file__).resolve().parent
O = (0, 0)
X = (1, 0)
NAMES = ('box2x2 box2x3 box3x3 box4x4 rough2 rough4 rough6 rough8 '
         'star3 star4 star6 hex1 hex2 hex3 sun triangle diamond wheel').split()


def require(ok, msg):
    if not ok:
        raise ValueError(msg)


def sub(a, b):
    return a[0]-b[0], a[1]-b[1]


def rot(a, z):
    x, y = a
    return (-y, x) if z == 4 else (-y, x+y)


def directions(z):
    p = X
    ans = []
    while p not in ans:
        ans.append(p)
        p = rot(p, z)
    return ans


def canonical(a, b):
    return tuple(sorted((a, b)))


def orbits(edges, z):
    # Send a distinguished edge to [0, X] in both senses, with both chiralities.
    # Every embedding through the distinguished edge occurs exactly once.
    indices = defaultdict(list)
    for i, ab in enumerate(edges):
        for a, b in (ab, ab[::-1]):
            v = sub(b, a)
            p, q = X, (0, 1)
            while v != X:
                p, q, v = rot(p, z), rot(q, z), rot(v, z)
            for sign in (1, -1):
                def place(t):
                    x, y = sub(t, a)
                    u, w = p[0]*x+q[0]*y, p[1]*x+q[1]*y
                    return (u+(w if sign < 0 and z != 4 else 0), sign*w)
                for j, (c, d) in enumerate(edges):
                    if i != j:
                        indices[canonical(place(c), place(d))].append((i, j))
    return indices


def neighbours(z):
    dirs = directions(z)
    if z == 3:
        dirs = dirs[::2]
    return {canonical(O, v) for v in dirs[1:]} | {canonical(X, sub(X, v)) for v in dirs[1:]}


def degree(name):
    if name.startswith('star'):
        return int(name[-1])
    if name.startswith(('box', 'rough')):
        return 4
    return 3 if name.startswith('hex') or name == 'sun' else 6


def geometry(name, z, edges, groups):
    dirs = directions(z)
    if name.startswith(('box', 'rough')):
        if name.startswith('box'):
            width, height = map(int, name[3:].split('x'))
            vertices = {(i, j) for i in range(width) for j in range(height)}
            expect = {canonical(a, b) for a, b in combinations(vertices, 2)
                      if sub(a, b) in dirs}
        else:
            n = int(name[5:])//2
            def shell(a, b):
                # Midpoints, doubled, measured from centre (1/2,-1/2).
                x, y = a[0]+b[0]-1, a[1]+b[1]+1
                return max((abs(x)-1)//2 if a[0] == b[0] else abs(x)//2-1,
                           (abs(y)-1)//2 if a[1] == b[1] else abs(y)//2)
            vertices = {(i, j) for i in range(-n, n+2) for j in range(-n, n)}
            expect = {canonical(a, b) for a, b in combinations(vertices, 2)
                      if sub(a, b) in dirs and (a[0] != b[0] or -n < a[0] <= n)}
            require(groups == [shell(a, b) for a, b in edges], 'incorrect shells')
    elif name.startswith('star'):
        expect = {canonical(O, v) for v in dirs[::2 if z == 3 else 1]}
    elif name in ('triangle', 'diamond', 'wheel'):
        count = dict(triangle=2, diamond=3, wheel=6)[name]
        vertices = [O] + dirs[:count]
        expect = {canonical(a, b) for a, b in combinations(vertices, 2)
                  if sub(a, b) in dirs}
    else:
        k = 1 if name == 'sun' else int(name[-1])
        centres = [O, (1, 1), (-1, 2)][:k]
        expect = set()
        for p in centres:
            for a, b in combinations(dirs, 2):
                if sub(a, b) in dirs:
                    expect.add(canonical(sub(p, a), sub(p, b)))
        if name == 'sun':
            expect.update(canonical(v, sub(v, sub(O, v))) for v in dirs)
    require(len(edges) == len(expect) and set(edges) == expect, 'wrong edge set')


def check_matching(edges, cap):
    """Exhibit a matching attaining the vertex-count upper bound."""
    vertices = {v for e in edges for v in e}
    require(len(vertices)//2 == cap, 'wrong matching cap')
    def reach(free, k):
        if not k:
            return True
        if len(free) < 2*k:
            return False
        links = {a: [] for a in free}
        for a, b in edges:
            if a in free and b in free:
                links[a].append(b)
                links[b].append(a)
        v = min(links, key=lambda a: len(links[a]))
        return (any(reach(free-{v, w}, k-1) for w in links[v])
                or reach(free-{v}, k))
    require(reach(vertices, cap), 'unattained matching bound')


def ldl(matrix, rank=None):
    """Exact column elimination. Reconstruct the input from the factors."""
    n = len(matrix)
    a = [row[:] for row in matrix]
    columns = []
    for j in range(n):
        p = a[j][j]
        require(p >= 0, 'negative pivot')
        if p == 0:
            require(not any(a[j]), 'null pivot with nonzero row')
            continue
        col = [row[j]/p for row in a]
        columns.append((p, col))
        for i in range(j, n):
            if col[i]:
                for k in range(j, n):
                    a[i][k] -= p*col[i]*col[k]
    if rank is not None:
        require(len(columns) == rank, 'wrong rank')
    for i, row in enumerate(matrix):
        for j, v in enumerate(row):
            require(v == sum(p*c[i]*c[j] for p, c in columns), 'LDL reconstruction')
    return columns


def cyclic(first):
    return [[first[(j-i) % len(first)] for j in range(len(first))] for i in range(len(first))]


def dual(name, z, edges, groups, idx, single, s, t, w):
    """Build the dual from the orbits, without using the generator's pair test."""
    m = len(edges)
    if not single:
        angles = [Q(1)] + [-Q(1, 2*z-2)]*(z-1)
    elif name == 'triangle':
        angles = [Q(k, 24) for k in (24, 13, -9, -20, -9, 13)]
    elif z == 4:
        angles = list(map(Q, (1, 0, -1, 0)))
    else:
        angles = [Q(k, 2) for k in (2, 1, -1, -2, -1, 1)]
    ldl(cyclic(angles))
    dirs = directions(z)[::2 if z == 3 else 1]
    values = {}
    for a, d in zip(dirs[1:], angles[1:]):
        values[canonical(O, a)] = values[canonical(X, sub(X, a))] = d
    if single and name != 'triangle':
        for a in dirs:
            if a not in (X, sub(O, X)):
                values[canonical(a, sub(a, sub(O, X)))] = Q(1, z-2)
    require(sum(values.values()) == -1, 'nonzero global square')
    mat = [[Q(i == j) for j in range(m)] for i in range(m)]
    for edge, d in values.items():
        for i, j in idx.get(edge, []):
            mat[i][j] += d/4
    require(sum(map(sum, mat)) == t, 'second moment')
    if single:
        deg = {a: sum(a in e for e in edges) for a in {v for e in edges for v in e}}
        high = max(deg.values())
        eligible = [i for i, (a, b) in enumerate(edges)
                    if min(deg[a], deg[b]) < high or min(deg.values()) == high]
        require(sorted(groups) == [0]*(m-1)+[1] and groups.index(1) in eligible,
                'ineligible marked edge')
        for i in eligible:
            r = sum(mat[i])
            ldl([[t, r, Q(m)], [r, Q(1), Q(1)], [Q(m), Q(1), s]])
    elif not name.startswith('rough'):
        require(groups == list(range(m)), 'missing free weights')
    r = max(groups)+1
    u = [Q(groups.count(j)) for j in range(r)]
    b = [[Q(0)]*r for _ in range(r)]
    for i, j in enumerate(groups):
        for k, l in enumerate(groups):
            b[j][l] += mat[i][k]
    if name.startswith('rough'):
        require(r == int(name[5:])//2, 'shell count')
        for i, row in enumerate(b):
            require(u[i] == 16*i+8 and row[i] == 8*i+4, 'shell diagonal')
            for j in range(i):
                require(row[j] == (-4*i if j == i-1 else 0), 'shell coupling')
        require(w == [r*(r+1)-i*(i+1) for i in groups], 'shell formula')
        require(t == 4*r and s == 4*r*r*(r+1)**2, 'shell moments')
    for j, row in enumerate(b):
        require(sum(row[h]*w[groups.index(h)] for h in range(r)) == u[j],
                'wrong minimising vector')
    require(sum(w) == s and all(v == w[groups.index(g)] for g, v in zip(groups, w)),
            'inconsistent weights')
    ldl([[b[i][j]-u[i]*u[j]/s for j in range(r)] for i in range(r)], r-1)
    ldl(b, r)
    return ldl([row+[v] for row, v in zip(b, u)]+[u+[s]], r)


def primal(name, z, idx, single, weights, cap, g, threshold, corrected, second):
    """Expand all ordered words in the orbit sum, normalised per edge."""
    adj = neighbours(z)
    m = len(weights)
    a = 1/(cap*g) if corrected else Q(0)
    linear = 1/g+(1/cap if corrected else 0)
    diagonal = sum(x*x-a-2*x+linear for x in weights)
    c = {edge: sum(weights[i]*weights[j]-a for i, j in terms)/4
         for edge, terms in idx.items()}
    slope = m if not corrected else m-second/cap
    gain = slope*(1/threshold-1/g)
    dirs = directions(z)[::2 if z == 3 else 1]
    corner = canonical(O, dirs[1])
    if single:
        beta = c[corner]/6 if name == 'triangle' else c[canonical((0, 1), (1, 1))]
        row = [(beta-gain-diagonal)/2]
        for p in dirs[1:]:
            row.append(beta-c.get(canonical(O, p), 0))
        require(row == row[:1]+row[:0:-1], 'asymmetric star')
        for p in dirs[1:]:
            require(c.get(canonical(O, p), 0) == c.get(canonical(X, sub(X, p)), 0),
                    'edge reversal')
        ldl(cyclic(row))
    else:
        beta = c[corner]
        for edge in adj:
            delta = beta-c.get(edge, 0)
            if delta:
                require(name.endswith('-pairs') and delta > 0, 'uncovered adjacent pair')
                require(all(edge not in (canonical(O, v), canonical(X, sub(X, v)))
                            for v in (dirs[1], dirs[-1])), 'unexpected corner test')
            diagonal += delta/(2*z-2)
        require(diagonal+gain == beta, 'incorrect linear remainder')
    require(beta > 0 and all(d <= beta for edge, d in c.items() if edge not in adj),
            'negative disjoint remainder')
    return gain/beta


def certify(data, lines):
    result = []
    rows = iter(lines)
    for short in NAMES:
        extra = short.startswith('box') or short in ('diamond', 'triangle', 'wheel')
        z = degree(short)
        for name in ([short, short+'-pairs'] if extra else [short]):
            single = extra and name == short
            edges, groups, weights = [], [], []
            for x, y, u, v, i, weight in data[name]:
                require(all(type(a) is int for a in (x, y, u, v, i)), 'integer data')
                edges.append(canonical((x, y), (u, v)))
                groups.append(i)
                require(type(weight) is str and str(Q(weight)) == weight, 'weight syntax')
                weights.append(Q(weight))
            geometry(short, z, edges, groups)
            idx = orbits(edges, z)
            for tight in (False, True):
                key, *fields = next(rows).split()
                require(key == name+('-tight' if tight else ''), 'unexpected record')
                m, cap, t, s, k, w, h = map(Q, fields)
                require(m == len(edges) and 0 < h <= w <= k < cap <= m, 'range')
                require(k*m == t and w*s == m, 'lower-only thresholds')
                if short.startswith('rough') and short != 'rough2':
                    n = int(short[5:])
                    gm = Q(24*(n-1), (n+2)*(3*n*n+2*n-4))
                    require(h < w < gm < Q(8, n*n), 'square comparison')
                if tight:
                    require((t, s) == moments, 'changed moments')
                    check_matching(edges, cap)
                else:
                    require(cap == m, 'default radius')
                    moments = t, s
                    columns = dual(name, z, edges, groups, idx, single, s, t, weights)
                    result.append(name+' '+str(len(columns)))
                    result.extend(' '.join(map(str, [p]+c)) for p, c in columns)
                p = (m-h*s)/(cap-h)
                require(0 <= p <= s and cap*cap*p+h*h*(s-p) == t, 'endpoint masses')
                require((h < w) == (s*t > m*m), 'strict gain test')
                for threshold, profile, corr in [(k, [m/t]*len(edges), False),
                                                 (w, weights, False), (h, weights, True)]:
                    for g in (threshold, cap):
                        bound = primal(name, z, idx, single, profile, cap, g, threshold, corr, t)
                        require((bound > 0) if g > threshold else bound == 0, 'gap target')
                if tight or single or h == w:
                    break
    require(next(rows, None) is None and len(data) == len(NAMES)+7, 'extra data')
    return '\n'.join(result)+'\n'


def reject(value):
    raise ValueError(f'invalid number {value}')


def unique(pairs):
    require(len(dict(pairs)) == len(pairs), 'duplicate field')
    return dict(pairs)


def controls(data, lines):
    for change in ('edge', 'weight', 'mask', 'threshold', 'rank', 'pivot'):
        bad = deepcopy(data)
        record = bad['box2x2'][0]
        table = lines[:]
        try:
            if change == 'edge':
                record[0] = 5
            elif change == 'weight':
                record[-1] = '2'
            elif change == 'mask':
                record[-2] = 2
            elif change == 'threshold':
                table[0] = table[0][:-3]+'1/2'
            elif change == 'rank':
                ldl([[Q(1)]], 0)
            else:
                ldl([[Q(0), Q(1)], [Q(1), Q(1)]])
            certify(bad, table)
        except ValueError:
            continue
        raise RuntimeError(f'accepted damaged {change}')


if __name__ == '__main__':
    data = json.loads((ROOT/'profiles.json').read_text(encoding='ascii'),
                      parse_float=reject, parse_constant=reject, object_pairs_hook=unique)
    lines = (ROOT/'summary.txt').read_text(encoding='ascii').splitlines()
    ledger = certify(data, lines)
    if sys.argv[1:] == ['--factors']:
        print(ledger, end='')
    else:
        require(ledger == (ROOT/'factors.txt').read_text(encoding='ascii'), 'factor ledger')
        controls(data, lines)
        print('Plane: 25 covers, 36 moment records, both endpoints, three classes')

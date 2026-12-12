"""Reconstruct weighted local Grams and check every wedge of each finite graph."""
import json
from collections import Counter
from fractions import Fraction as F
from itertools import combinations, permutations, product
from pathlib import Path


def require(ok, context):
    if not ok:
        raise ValueError(context)


def rational(s):
    require(type(s) is str and str(F(s)) == s, "non-canonical fraction")
    return F(s)


def unique(pairs):
    require(len(dict(pairs)) == len(pairs), "duplicate field")
    return dict(pairs)


def reject(token):
    raise ValueError(f"unexpected number {token}")


def gram(n, columns):
    out = [[0] * n for _ in range(n)]
    last = -1
    for weight, entries in columns:
        d = rational(weight)
        require(d > 0, "LDL pivot")
        col = {}
        for index, value in entries:
            require(type(index) is int and last < index < n, "column order")
            col[index] = rational(value)
            last = index
        require(col and col[min(col)] == 1, "unit triangular column")
        last = min(col)
        for i in col:
            for j in col:
                out[i][j] += d * col[i] * col[j]
    return out


def multipartite(*sizes):
    parts = [part for part, size in enumerate(sizes) for _ in range(size)]
    return [(u, v, 1) for u in range(len(parts)) for v in range(u)
            if parts[u] != parts[v]]


def polygon(n):
    return [(i-1 if i else n-1, i, 1) for i in range(n)]


def joint_test(lap, edges, gap, radius, null_vector):
    """Check the support-product identity at b=1 and r=0."""
    n = len(lap)
    d = range(n)
    # Balanced connected templates have a sign vector spanning the kernel.
    # The unbalanced triangle is invertible and uses the zero vector here.
    require(all(sum(row[j]*null_vector[j] for j in d) == 0 for row in lap), "kernel")
    support = [[int(i == j) - F(null_vector[i]*null_vector[j], n) for j in d] for i in d]
    profile = [[0]*n for _ in d]
    for t, (i, j, w) in enumerate(edges):
        value = F(t+1, len(edges))*w
        profile[i][i] += abs(value)
        profile[j][j] += abs(value)
        profile[i][j] -= value
        profile[j][i] -= value
    u = F(1)/(gap*radius)
    for i, j in product(d, repeat=2):
        square = mixed = expanded = 0
        for k in d:
            square += (profile[i][k]-support[i][k])*(profile[k][j]-support[k][j])
            mixed += (lap[i][k]-gap*support[i][k])*(radius*support[k][j]-lap[k][j])
            expanded += profile[i][k]*profile[k][j] - u*lap[i][k]*lap[k][j]
        expanded += (F(1)/gap + u*gap)*lap[i][j] - 2*profile[i][j]
        require(square + u*mixed == expanded, "joint support identity")


def templates(data):
    neg = F(-3, 2)
    shapes = {
        "wedge": ([(0, 1, 1), (2, 1, 1)], 1, 3),
        "square": (polygon(4), 2, 4),
        "hexagon": (polygon(6), 1, 4),
        "row": (polygon(30), F(1, 24), 4),
        "triple": (polygon(3), 3, 3),
        "tetrahedron": (multipartite(1, 1, 1, 1), 4, 4),
        "line": (multipartite(*([1]*10)), 10, 10),
        "octahedron": (multipartite(2, 2, 2), 4, 6),
        "branch": (multipartite(2, 2, 2, 1), 5, 7),
        "braid": (multipartite(3, 3), 3, 6),
        "frustrated": ([(0, 1, neg), (0, 2, neg), (1, 2, neg)], F(3, 2), 6),
        "rectangle": ([(0, 1, neg), (2, 3, neg), (1, 2, 2), (0, 3, 2)], 3, 7),
    }
    require(shapes.keys() == data.keys(), "patch catalogue")
    result = {}
    for key, (edges, gap, top) in shapes.items():
        n = 1 + max(max(i, j) for i, j, _ in edges)
        nb = [set() for _ in range(n)]
        lap = [[0]*n for _ in range(n)]
        for i, j, w in edges:
            nb[i].add(j)
            nb[j].add(i)
            b = {i: 1, j: -1 if w > 0 else 1}
            for u in b:
                for v in b:
                    lap[u][v] += abs(w)*b[u]*b[v]
        null_vector = {"rectangle": [1, -1, -1, 1], "frustrated": [0]*3}.get(key, [1]*n)
        joint_test(lap, edges, gap, top, null_vector)
        g, r, low, high = data[key]
        require((rational(g), rational(r)) == (gap, top), key)
        for sign, endpoint, cols in [(1, gap, low), (-1, top, high)]:
            matrix = gram(n, cols)
            for i, j in product(range(n), repeat=2):
                square = sum(lap[i][k]*lap[k][j] for k in range(n))
                require(matrix[i][j] == sign*(square-endpoint*lap[i][j]), key)
            if key != "row" or sign < 0:
                nullity = int(key != "frustrated")
                require(n-len(cols) > nullity, "endpoint not attained")
        wedges = [(i, u, v) for i in range(n) for u, v in combinations(nb[i], 2)]
        result[key] = (edges, gap, top, wedges, n)
    return result


def pair(a, b):
    return (a, b) if a < b else (b, a)


class Cover:
    """Apply embedded factors, including the negative coefficients at overlaps."""

    def __init__(self, patches, size, edges):
        self.patches = patches
        self.size = size
        self.weights = {}
        self.incident = [set() for _ in range(size)]
        self.mass = [Counter() for _ in range(size)]
        for a, b, w in edges:
            require(0 <= a < size and 0 <= b < size and a != b and w, "graph edge")
            e = pair(a, b)
            require(e not in self.weights, "multiple edge")
            self.incident[a].add(b)
            self.incident[b].add(a)
            self.weights[e] = w
        self.score = {e: 2*abs(w) for e, w in self.weights.items()}

    def patch(self, key, vertices, coeff=1, trace=False):
        edges, low, high, wedges, n = self.patches[key]
        require(len(set(vertices)) == len(vertices) == n, "patch embedding")
        if trace:
            high = 2*sum(abs(w) for _, _, w in edges)
        endpoint = low if coeff >= 0 else high
        for i, j, w in edges:
            e = pair(vertices[i], vertices[j])
            require(self.weights[e] == w, key)
            self.score[e] += coeff*(endpoint-2*abs(w))
        for i, j, k in wedges:
            self.mass[vertices[i]][pair(vertices[j], vertices[k])] += coeff

    def complete_wedges(self, positive=False):
        for i, neighbours in enumerate(self.incident):
            for j, k in combinations(neighbours, 2):
                delta = 1-self.mass[i][pair(j, k)]
                if delta:
                    require(not positive or delta > 0, "negative wedge")
                    self.patch("wedge", [j, i, k], delta)

    def check(self, title, target, diameter=None, eigenvector=None, gap=None):
        for i, neighbours in enumerate(self.incident):
            for j, k in combinations(neighbours, 2):
                require(self.mass[i][pair(j, k)] == 1, "incorrect wedge count")
        bound = min(self.score.values())
        require(bound == target, f"{title} produced {bound}")
        baseline = "weighted"
        if diameter is not None:
            require(set(self.weights.values()) == {1}, "diameter normalisation")
            # Large inputs have a transitive symmetry action.
            diam = 0
            for start in range(self.size if self.size < 10 else 1):
                seen = {start}
                frontier = [start]
                depth = -1
                while frontier:
                    frontier = set().union(*(self.incident[v] for v in frontier)) - seen
                    seen.update(frontier)
                    depth += 1
                require(len(seen) == self.size, "disconnected graph")
                diam = max(diam, depth)
            require(diameter == diam, "diameter mismatch")
            baseline = F(4, self.size*diameter)
        if eigenvector is not None:
            require(len(eigenvector) == self.size and any(eigenvector), "test vector")
            for i, neighbours in enumerate(self.incident):
                image = 0
                for j in neighbours:
                    w = self.weights[pair(i, j)]
                    image += abs(w)*eigenvector[i] - w*eigenvector[j]
                require(image == gap*eigenvector[i], "eigenvector")
        print(f"{title:25} {self.size:4} {str(bound):>7} {str(baseline):>12}")


def flat_tori(patches):
    ring = Cover(patches, 1000, polygon(1000))
    ring.complete_wedges()
    ring.check("cycle", 0, 500)

    def vertex(x, y):
        return (x % 30)*30 + y % 30

    grid = [(vertex(x, y), vertex(x+u, y+v), 1) for x, y in product(range(30), repeat=2)
            for u, v in ((0, 1), (1, 0))]
    for winding in (False, True):
        torus = Cover(patches, 900, grid)
        for x, y in product(range(30), repeat=2):
            torus.patch("square", [vertex(x, y), vertex(x+1, y),
                                   vertex(x+1, y+1), vertex(x, y+1)])
        if winding:
            for i in range(30):
                torus.patch("row", [vertex(i, j) for j in range(30)])
                torus.patch("row", [vertex(j, i) for j in range(30)])
            torus.check("grid with rows", F(1, 24), 30)
        else:
            torus.complete_wedges()
            torus.check("grid with turns", 0, 30)

    def site(x, y, side):
        return ((x % 22)*22 + y % 22)*2 + side

    honey = Cover(patches, 968, (
        (site(x, y, 0), site(x+u, y+v, 1), 1)
        for x, y in product(range(22), repeat=2)
        for u, v in ((0, 0), (1, 0), (0, 1))))
    for x, y in product(range(22), repeat=2):
        honey.patch("hexagon", [site(x, y, 0), site(x+1, y, 1), site(x+1, y, 0),
                                site(x+1, y+1, 1), site(x, y+1, 0), site(x, y+1, 1)])
    honey.check("honeycomb", 0, 29)


def hamming(patches):
    lines = []
    for scale in (1, 10, 100):
        for start in range(1000):
            if start // scale % 10 == 0:
                lines.append([start + scale*i for i in range(10)])
    graph = Cover(patches, 1000, ((i, j, 1) for row in lines for i, j in combinations(row, 2)))
    for row in lines:
        graph.patch("line", row)
    for a, b, c in [(1, 10, 100), (10, 100, 1), (100, 1, 10)]:
        for x, y in combinations(range(10), 2):
            for u, v in combinations(range(10), 2):
                for w in range(10):
                    graph.patch("square", [a*i+b*j+c*w for i, j in
                                           [(x, u), (x, v), (y, v), (y, u)]])
    graph.check("Hamming", 10, 3, [i % 10 * 2 - 9 for i in range(1000)], 10)


def transpositions(patches):
    group = list(permutations(range(6)))
    index = {g: i for i, g in enumerate(group)}
    moves = list(combinations(range(6), 2))

    def step(g, move):
        p = list(g)
        i, j = move
        p[i], p[j] = p[j], p[i]
        return index[tuple(p)]

    graph = Cover(patches, 720, ((i, j, 1) for i, g in enumerate(group)
                                 for m in moves if i < (j := step(g, m))))
    for i, g in enumerate(group):
        for m, n in combinations(moves, 2):
            if set(m).isdisjoint(n):
                j = step(g, m)
                square = [i, j, step(group[j], n), step(g, n)]
                if min(square) == i:
                    graph.patch("square", square)
        for triple in combinations(range(6), 3):
            odd = [step(g, move) for move in combinations(triple, 2)]
            even = [step(group[odd[0]], move) for move in combinations(triple, 2)]
            if min(even+odd) == i:
                graph.patch("braid", even+odd)
    graph.check("S6 transpositions", 6, 5, [2*g[0]-5 for g in group], 6)


def modular(patches, p, diameter):
    def reduce(g):
        return min(tuple(e % p for e in g), tuple(-e % p for e in g))

    def move(g, s):
        a, b, c, d = g
        e, f, h, k = s
        return reduce((a*e+b*h, a*f+b*k, c*e+d*h, c*f+d*k))

    s = (0, -1, 1, 0)
    t = (0, -1, 1, 1)
    elements = [reduce((1, 0, 0, 1))]
    index = {elements[0]: 0}
    for g in elements:
        for m in (s, t):
            h = move(g, m)
            if h not in index:
                index[h] = len(elements)
                elements.append(h)
    n = len(elements)
    require(n == p*(p*p-1)//2, "group order")
    edges = []
    triangles = []
    for i, g in enumerate(elements):
        j = index[move(g, s)]
        if i < j:
            edges.append((i, j, 1))
        nxt = move(g, t)
        tri = [i, index[nxt], index[move(nxt, t)]]
        edges.append((i, tri[1], 1))
        if i == min(tri):
            triangles.append(tri)
    graph = Cover(patches, n, edges)
    require(all(len(row) == 3 for row in graph.incident), "cubic degree")
    for tri in triangles:
        graph.patch("triple", tri)
    graph.complete_wedges()
    graph.check(f"PSL2({p})", -2, diameter)
    # The lazy walk is (I+A)/4. Minorise it by the uniform kernel.
    counts = [1] + [0]*(n-1)
    for _ in range(128):
        counts = [counts[i] + sum(counts[j] for j in nb)
                  for i, nb in enumerate(graph.incident)]
    require(sum(counts) == 4**128 and min(counts) > 0, "walk counts")
    # Find the largest millesimal whose inequality holds in integers.
    total = 4**128 - n*min(counts)
    m = 0
    while (4000-m-1)**128 >= total * 1000**128:
        m += 1
    require(m == {5: 124, 7: 86, 11: 31}[p], "walk minorisation")
    print(f"  128-step comparison {F(m, 1000)}")


def prisms(patches):
    # Derive the unsigned templates by rescaling K3 and switching two vertices
    # of the signed rectangle. Both operations preserve the endpoint factors
    # up to a scalar and conjugation by a diagonal sign matrix.
    patches = patches.copy()
    for key, scale, signs in [("triple", F(3, 2), (1, 1, 1)),
                              ("rectangle", 1, (1, -1, -1, 1))]:
        edges, lo, hi, wedges, n = patches[key]
        unsigned = [(i, j, w*scale*signs[i]*signs[j]) for i, j, w in edges]
        patches["positive " + key] = (unsigned, lo*scale, hi*scale, wedges, n)
    for sign in (-1, 1):
        graph = Cover(patches, 6, [(a, b, sign*F(3, 2)) for i in (0, 3)
                                   for a, b in combinations(range(i, i+3), 2)]
                      + [(v, v+3, 2) for v in range(3)])
        for i in (0, 3):
            graph.patch("frustrated" if sign < 0 else "positive triple", [i, i+1, i+2])
        for u, v in combinations(range(3), 2):
            graph.patch("rectangle" if sign < 0 else "positive rectangle", [u, v, v+3, u+3])
        if sign < 0:
            graph.check("signed prism", F(3, 2), None, [1, -1, 0]*2, F(3, 2))
        else:
            graph.check("weighted prism", 2, None, [1]*3 + [-1]*3, 4)


def descent(graph):
    # Evaluate Oppenheim's normalised two-dimensional link criterion on the
    # pure complex containing all triangles of K_{2,2,2,2}.
    parts = multipartite(2, 2, 2)
    link_edges, gap, radius, _, _ = graph.patches["octahedron"]
    require(parts == link_edges, "link template")
    for nb in graph.incident:
        vertices = sorted(nb)
        expected = {pair(vertices[i], vertices[j]) for i, j, _ in link_edges}
        actual = {pair(i, j) for i, j in combinations(nb, 2)
                  if pair(i, j) in graph.weights}
        require(len(nb) == 6 and actual == expected, "triangle link")
    for i, j in graph.weights:
        require(len(graph.incident[i] & graph.incident[j]) == 4, "triangle multiplicity")
    normalised = F(gap, 4)
    require(normalised > F(1, 2) and F(radius, 4) < 2, "link normalisation")
    require(6*(2 - 1/normalised) == 6, "link descent")


def dual(graph, catalogue, tips, mode, bound):
    """A unit mass on edges and free wedge prices bound every signed cover."""
    small = graph.size == 5
    loose = mode == "trace" and not small
    capped = mode == "capped"
    tip_budget = F(1, 7) if loose else F(1)
    if capped:
        tip_budget = F(17, 23)
    mass = {e: (tip_budget / (6 if small else 12) if tips.intersection(e)
                else (1-tip_budget) / (3 if small else 12)) for e in graph.weights}
    require(sum(mass.values()) == 1 and min(mass.values()) >= 0, "dual edge mass")
    prices = {}
    for i, neighbours in enumerate(graph.incident):
        for j, k in combinations(neighbours, 2):
            a, b = sorted((pair(i, j), pair(i, k)))
            weight = mass[a] + mass[b]
            if not tips.intersection((i, j, k)):
                price = weight if mode != "lower" else F(1, 1 if small else 6)
                if capped:
                    price = F(0)
            elif mode == "lower" or loose or capped or tips == {j, k}:
                price = -weight
            else:
                price = weight / (2 if small else 3)
            prices[a, b] = price
            catalogue.append(("wedge", [j, i, k]))
    if capped:
        core = [e for e in mass if not tips.intersection(e)]
        disjoint = [w for w in combinations(sorted(core), 2) if w not in prices]
        for w in disjoint:
            prices[w] = 22*(1-tip_budget) / len(disjoint)
            require(prices[w] >= 0, "disjoint dual constraint")
    for key, vertices in catalogue:
        edges, low, high, _, _ = graph.patches[key]
        supported = [pair(vertices[i], vertices[j]) for i, j, _ in edges]
        weight = sum(mass[e] for e in supported)
        price = sum(prices.get(tuple(sorted(w)), 0) for w in combinations(supported, 2))
        if mode in {"trace", "capped"} and not tips.intersection(vertices):
            # Only the designated overlap uses the trace relaxation.
            if key != "wedge":
                high = 2*len(edges)
        require(weight*(low-2) <= price, "lower dual constraint")
        require(mode == "lower" or price <= weight*(high-2), "upper dual constraint")
    require(2 + sum(prices.values()) == bound, "duality gap")


def overlaps(patches, covers):
    require(covers.keys() == {"tetrahedron", "branch"}, "overlap classes")
    for branch, core, n, targets in [
            ("tetrahedron", "triple", 5, [0, 3, 3]),
            ("branch", "octahedron", 8, [-2, F(16, 7), 4])]:
        tips = {n-2, n-1}
        edges = (multipartite(1, 1, 1, 2) if n == 5 else multipartite(2, 2, 2, 2))
        cases = dict(zip(("lower", "trace", "exact"), targets))
        if n == 8:
            cases["capped"] = F(-16, 23)
        require(covers[branch].keys() == cases.keys(), "classes")
        for mode, target in cases.items():
            bound, x, z = map(rational, covers[branch][mode])
            require(bound == target and (mode != "lower" or min(x, z) >= 0), mode)
            graph = Cover(patches, n, edges)
            catalogue = [(branch, [i for i in range(n) if i != t]) for t in tips]
            catalogue.append((core, list(range(n-2))))
            for key, vertices in catalogue:
                trace = mode in {"trace", "capped"} and key == core
                graph.patch(key, vertices, x if key == branch else z, trace)
            if mode == "capped":
                for a, b in combinations(graph.weights, 2):
                    if set(a).isdisjoint(b):
                        count = sum(x if key == branch else z for key, v in catalogue
                                    if set(a+b).issubset(v))
                        require(count <= 1, "disjoint pair cap")
            graph.complete_wedges(mode == "lower")
            graph.check(f"{branch} {mode}", bound, 2, [0]*(n-2) + [1, -1], n-2)
            dual(graph, catalogue, tips, mode, bound)
            if n == 8 and mode == "exact":
                descent(graph)


def verify(source):
    data = json.loads(source, object_pairs_hook=unique, parse_float=reject, parse_constant=reject)
    require(data.keys() == {"patches", "covers"}, "certificate fields")
    patches = templates(data["patches"])
    print("graph                        N   bound   McKay bound")
    overlaps(patches, data["covers"])
    prisms(patches)
    flat_tori(patches)
    transpositions(patches)
    hamming(patches)
    for p, diameter in [(5, 10), (7, 12), (11, 17)]:
        modular(patches, p, diameter)
    return patches


def main():
    source = Path(__file__).with_name("factors.json").read_text(encoding="utf-8")
    patches = verify(source)
    # Negative controls run without touching the committed witness.
    for body in ('{"x":0,"x":1}', '{"x":1.2}'):
        try:
            json.loads(body, object_pairs_hook=unique, parse_float=reject)
        except ValueError:
            continue
        raise RuntimeError("invalid JSON accepted")
    invalid = json.loads(source)["patches"]
    invalid["wedge"][3][0][0] = "-1"
    try:
        templates(invalid)
    except ValueError:
        pass
    else:
        raise RuntimeError("negative Gram pivot accepted")
    for coefficient in (-1, 0, 2):
        graph = Cover(patches, 3, polygon(3))
        graph.patch("triple", [0, 1, 2], coefficient)
        try:
            graph.check("invalid", min(graph.score.values()))
        except ValueError:
            continue
        raise RuntimeError("incorrect pair multiplicity accepted")


if __name__ == "__main__":
    main()

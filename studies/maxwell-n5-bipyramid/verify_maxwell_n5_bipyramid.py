"""Rebuild the two certificates using only rational outward bounds."""

from fractions import Fraction as Q
from itertools import permutations, combinations
from math import isqrt
from pathlib import Path
import json

S = 10**18
R = Q(1, 100000)
D = range(3)
SEEDS = {
    "28/25": [
        ("O", "0", "0"),
        ("Z", "0", ".130046646467257774"),
        ("E-", "-.013700537039088137", "0"),
        ("V+ inner", ".032486718212488877", ".13617274636470497"),
        ("V+ outer", ".18284770421673949", ".272748475421751022"),
    ],
    "1": [
        ("O", "0", "0"),
        ("E+", ".082719664892414726", "0"),
        ("V+", ".288850238587750738", ".264320933887183669"),
    ],
}


def require(ok, message):
    if not ok:
        raise ArithmeticError(message)


def floor(a):
    return a.numerator * S // a.denominator


def outer(a, b):
    return I(Q(floor(a), S), Q(-floor(-b), S))


def root(a):
    return Q(isqrt(a.numerator * S * S // a.denominator), S)


class I:
    def __init__(self, a, b=None):
        self.l = Q(a)
        self.u = self.l if b is None else Q(b)
        require(self.l <= self.u, "empty interval")

    def __add__(self, b):
        b = iv(b)
        return I(self.l + b.l, self.u + b.u)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.u, -self.l)

    def __sub__(self, b):
        return self + -b

    def __rsub__(self, b):
        return -self + b

    def __mul__(self, b):
        b = iv(b)
        v = (self.l * b.l, self.l * b.u, self.u * b.l, self.u * b.u)
        return outer(min(v), max(v))

    __rmul__ = __mul__

    def __truediv__(self, b):
        b = iv(b)
        require(b.sign(), "zero divisor")
        return self * outer(1 / b.u, 1 / b.l)

    def sq(self):
        return outer(
            min(self.l**2, self.u**2) if self.sign() else Q(0), self.mag() ** 2
        )

    def mag(self):
        return max(-self.l, self.u)

    def sign(self):
        return int(self.l > 0) - int(self.u < 0)

    def mid(self):
        return (self.l + self.u) / 2

    def pair(self):
        return [floor(self.l), -floor(-self.u)]


def iv(a):
    return a if isinstance(a, I) else I(a)


def powers(d):
    require(d.l > 0, "pole")
    a, b = root(d.l), root(d.u) + Q(1, S)
    require(0 < a and a * a <= d.l and b * b >= d.u, "sqrt")
    return [outer(1 / (d.u**k * b), 1 / (d.l**k * a)) for k in (1, 2)]


def sources(h):
    t = root(Q(3))
    y = I(t / 2, (t + Q(1, S)) / 2)
    return [(1, 0, 0), (Q(-1, 2), y, 0), (Q(-1, 2), -y, 0), (0, 0, h), (0, 0, -h)]


def evaluate(x, p):
    e = [I(0)] * 3
    j = [[I(0)] * 3 for _ in D]
    for a in p:
        v = [iv(x[i]) - a[i] for i in D]
        f, g = powers(sum(t.sq() for t in v))
        for i in D:
            e[i] += v[i] * f
            for k in D:
                j[i][k] += (f if i == k else 0) - 3 * v[i] * v[k] * g
    return e, j


def inverse(j):
    a = [[x.mid() for x in row] + [Q(i == k) for k in D] for i, row in enumerate(j)]
    for i in D:
        a[i] = [x / a[i][i] for x in a[i]]
        for k in D:
            if k != i:
                a[k] = [x - a[k][i] * y for x, y in zip(a[k], a[i])]
    return [row[3:] for row in a]


def inertia(j):
    require(not sum(j[i][i] for i in D).sign(), "trace")
    for order in permutations(D):
        a = [[-j[i][k] for k in order] for i in order]
        minors = [I(1)]
        for i in D:
            pivot = a[i][i]
            if not pivot.sign():
                break
            for k in range(i + 1, 3):
                for l in range(i + 1, 3):
                    a[k][l] = (pivot * a[k][l] - a[k][i] * a[i][l]) / minors[-1]
            minors.append(pivot)
        if len(minors) == 4:
            index = sum(x.sign() != y.sign() for x, y in zip(minors, minors[1:]))
            require(index in (1, 2), "definite")
            return order, [x.pair() for x in minors[1:]], index
    raise ArithmeticError("unresolved inertia")


def certify(label, c, p):
    b = [I(x - R, x + R) for x in c]
    e, j = evaluate(b, p)
    require(all(not x.sign() for x in e), "field")
    f, m = evaluate(c, p)
    y = inverse(m)
    rows = []
    for i in D:
        shift = sum(y[i][k] * f[k] for k in D).mag()
        norm = sum((int(i == l) - sum(y[i][k] * j[k][l] for k in D)).mag() for l in D)
        require(norm < 1 and shift + R * norm < R, "Krawczyk")
        rows.append([-floor(-norm), -floor(-shift)])
    order, minors, index = inertia(j)
    return dict(
        orbit=label,
        centre=[floor(x) for x in c],
        rows=rows,
        permutation=order,
        minors=minors,
        index=index,
    )


def centres(key):
    for label, x, z in SEEDS[key]:
        x, z = Q(x), Q(z)
        y = (sources(Q(key))[1][1] * x).mid()
        y = Q(floor(y), S)
        for a, b in [(x, 0), (-x / 2, y), (-x / 2, -y)] if x else [(x, 0)]:
            for t in [z, -z] if z else [z]:
                yield label, [Q(floor(Q(u)), S) for u in (a, b, t)]


def exclude(h, reps):
    require(h >= 1, "pole separation")
    # Cover the convex hull in the mirror half-plane by a rectangle.
    stack = [(I(Q(-1, 2), 1), I(0, h), 0)]
    counts = dict(pole=0, box=0, field=0, linear=0)
    while stack:
        x, z, depth = stack.pop()
        require(depth < 100, "subdivision limit")
        if any((x - a).mag() <= R and (z - b).mag() <= R for a, b in reps):
            counts["box"] += 1
            continue
        if any(
            (x - a).mag() ** 2 + (z - b).mag() ** 2 <= Q(1, 16)
            for a, b in [(1, 0), (0, h)]
        ):
            counts["pole"] += 1
            continue
        # The off-plane pair contributes twice the same planar field.
        terms = [
            (x - 1, z, 0, 1),
            (x + Q(1, 2), z, Q(3, 4), 2),
            (x, z - h, 0, 1),
            (x, z + h, 0, 1),
        ]
        ds = [a.sq() + b.sq() + c for a, b, c, _ in terms]
        if all(d.l > 0 for d in ds):
            u = v = A = B = C = I(0)
            for (a, b, _, n), d in zip(terms, ds):
                f, g = powers(d)
                u += n * a * f
                v += n * b * f
                A += n * (f - 3 * a.sq() * g)
                B -= 3 * n * a * b * g
                C += n * (f - 3 * b.sq() * g)
            if u.sign() or v.sign():
                counts["field"] += 1
                continue
            u = v = I(0)
            for a, b, c, n in terms:
                a, b = a.mid(), b.mid()
                f, _ = powers(I(a * a + b * b + c))
                u += n * a * f
                v += n * b * f
            u += A * (x - x.mid()) + B * (z - z.mid())
            v += B * (x - x.mid()) + C * (z - z.mid())
            if u.sign() or v.sign():
                counts["linear"] += 1
                continue
        if x.u - x.l >= z.u - z.l:
            stack.extend((a, z, depth + 1) for a in [I(x.l, x.mid()), I(x.mid(), x.u)])
        else:
            stack.extend((x, b, depth + 1) for b in [I(z.l, z.mid()), I(z.mid(), z.u)])
    return counts


def run(key):
    h = Q(key)
    boxes = [certify(label, c, sources(h)) for label, c in centres(key)]
    # A zero lies in the inner quarter cube. Check that each generator
    # maps that cube into a certified box of the same orbit.
    cosine, sine = Q(-1, 2), sources(h)[1][1]
    for a in boxes:
        x, y, z = [I(Q(c, S) - R / 4, Q(c, S) + R / 4) for c in a["centre"]]
        for image in [
            (cosine * x - sine * y, sine * x + cosine * y, z),
            (x, -y, z),
            (x, y, -z),
        ]:
            require(
                any(
                    a["orbit"] == b["orbit"]
                    and all((v - Q(c, S)).mag() < R for v, c in zip(image, b["centre"]))
                    for b in boxes
                ),
                "symmetry closure",
            )
    gap = min(
        max(abs(x - y) for x, y in zip(a["centre"], b["centre"]))
        for a, b in combinations(boxes, 2)
    )
    require(gap > 2 * R * S, "overlap")
    n1 = sum(a["index"] == 1 for a in boxes)
    n2 = len(boxes) - n1
    require(n2 - n1 == 4 and (n1 + n2 >= 18 > 16 if h != 1 else n1 + n2 == 10), "count")
    require(
        all(4 * (s + R * n) < R * S for a in boxes for n, s in a["rows"]),
        "orbit buffer",
    )
    reps = [
        (Q(a["centre"][0], S), Q(a["centre"][2], S))
        for a in boxes
        if a["centre"][1] == 0 and a["centre"][2] >= 0
    ]
    counts = exclude(h, reps)
    print(key, n1, n2, counts, flush=True)
    return dict(boxes=boxes, min_distance=gap, n1=n1, n2=n2, leaves=counts)


def lean_data(report):
    """Canonical Lean literals for the cleared bounds and centres."""

    def pairs(values):
        return "[" + ", ".join(f"({a}, {b})" for a, b in values) + "]"

    lines = ["-- Certificate data"]
    for name, case in zip(("target", "control"), report["cases"].values()):
        lines.append(f"def {name} : List Box := [")
        entries = []
        for box in case["boxes"]:
            x, y, z = box["centre"]
            entries.append(
                f"  ⟨{x}, {y}, {z},\n    {pairs(box['rows'])},\n    {pairs(box['minors'])}, {box['index']}⟩"
            )
        lines.append(",\n".join(entries) + "]\n")
    return "\n".join(lines)


if __name__ == "__main__":
    report = dict(scale=S, radius=int(R * S), cases={k: run(k) for k in SEEDS})
    Path(__file__).with_name("MAXWELL_N5_BIPYRAMID_CERT.json").write_text(
        json.dumps(report, indent=2) + "\n", encoding="ascii"
    )

    lean = Path(__file__).parent / "lean" / "MaxwellN5Bipyramid.lean"
    if lean.exists():
        require(
            lean.read_text(encoding="utf-8")
            .split("-- Certificate data")[1]
            .split("-- End data")[0]
            == lean_data(report).split("-- Certificate data")[1],
            "Lean data mismatch",
        )

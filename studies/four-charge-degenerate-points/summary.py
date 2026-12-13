"""Print the tables of README.md from the stored result files. Standard library only."""
import gzip, json, os
from collections import Counter
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "results")
def load(name):
    with gzip.open(os.path.join(R, name + ".json.gz"), "rt") as f: return json.load(f)

print("== Flat family, four positive charges: other equilibria per member")
for name in ("grid120", "rand7"):
    d = load(name); c = Counter((r["n"], tuple(sorted(r["idx"]))) for r in d)
    print(name, "members", len(d), "max others", max(r["n"] for r in d), "any index-1 other:", any(1 in r["idx"] for r in d))
    for k, v in sorted(c.items()): print("   others %d indices %s: %d" % (k[0], list(k[1]), v))
print("== Flat family, three positive and one negative charge")
d = load("mixed3"); d = [r for r in d if r["n"] >= 0]
c = Counter((r["n"], tuple(sorted(r["idx"]))) for r in d)
print("mixed3 members", len(d), "total charge negative in", sum(1 for r in d if r["Q"] < 0))
for k, v in sorted(c.items()): print("   others %d indices %s: %d" % (k[0], list(k[1]), v))
print("== Corank-one degenerate points by order (A_k), general position")
for name, label in (("climb1", "positive, seeds 0-119"), ("climb2", "positive, seeds 1000-1599"), ("sg_pos", "positive (second code path)"),
                    ("sg_31", "signs + + + -"), ("sg_22", "signs + + - -")):
    d = load(name)
    print(label, "| highest order reached:", sorted(Counter(max([o["K"] for o in r], default=2) for r in d).items()))
    for K in range(3, 10):
        g = [o["gK"] for r in d for o in r if o["K"] == K]
        if g:
            qmin = min(min(abs(x) for x in o["q"]) for r in d for o in r if o["K"] == K)
            print("   A%d: %4d points, g_%d > 0: %4d, < 0: %4d, range [%.3g, %.3g], smallest |charge| ratio %.2g" % (K, len(g), K, sum(x > 0 for x in g), sum(x < 0 for x in g), min(g), max(g), qmin))
print("== Mirror-symmetric family, order 5")
d = load("sym5"); print(len(d), "solutions;", sorted(Counter((s["signs"], "g5>0" if s["g"][5] > 0 else "g5<0") for s in d).items()))

import numpy as np, sys
from collections import Counter
from mixed import config_mixed, all_equilibria
from flat import config

def unfold_counts(a, q, eps, trials, seed=0, nstart=3000):
    rng = np.random.default_rng(seed)
    rmin = np.linalg.norm(a, axis=1).min()
    best = (0, None); c = Counter()
    for t in range(trials):
        da = rng.normal(size=a.shape)*eps*rmin
        dq = q*rng.normal(size=q.shape)*eps
        a2, q2 = a + da, q + dq
        ex = rng.normal(size=(3000, 3))*rmin*np.sqrt(eps)*np.exp(rng.uniform(-2.5, 1.5, size=(3000, 1)))
        pts = all_equilibria(a2, q2, nstart=nstart, seed=t, extra=ex)
        nd = [p for p in pts if abs(np.prod(p[1]))/np.abs(p[1]).max()**3 > 1e-9]
        c[len(nd)] += 1
        if len(nd) > best[0]: best = (len(nd), (a2, q2))
    return c, best

if __name__ == "__main__":
    for name, (a, q) in [("pos regular", config([1, 1, 1, 1])), ("mixed 2,2,2,-3", config_mixed([2, 2, 2, -3])),
                         ("mixed 1.5^3,-1.5", config_mixed([1.5, 1.5, 1.5, -1.5])), ("mixed 3,2,1.2,-3.2", config_mixed([3, 2, 1.2, -3.2]))]:
        for eps in (1e-2, 3e-3):
            c, best = unfold_counts(a, q, eps, 40)
            print(name, eps, sorted(c.items()))

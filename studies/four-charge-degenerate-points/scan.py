import numpy as np, sys, json, itertools
from multiprocessing import Pool
from flat import config, equilibria, nodes_indicator

def one(p):
    a, q = config(p)
    rmin = np.linalg.norm(a, axis=1).min()
    pts, _ = equilibria(a, q, nstart=1500, iters=70, seed=1)
    others = [(x, ev) for x, ev in pts if np.linalg.norm(x) > 2e-3*rmin]
    idx = [int((ev < 0).sum()) for x, ev in others]
    mindet = min([abs(np.prod(ev))/np.abs(ev).max()**3 for x, ev in others], default=0)
    return dict(p=[float(v) for v in np.asarray(p)/np.linalg.norm(p)], n=len(others), idx=idx,
                node=float(nodes_indicator(a, q)), mindet=float(mindet),
                dmin=float(min([np.linalg.norm(x)/rmin for x, ev in others], default=0)))

if __name__ == "__main__":
    mode = sys.argv[1]
    ps = []
    if mode == "grid":
        N = int(sys.argv[2])
        for c in itertools.combinations_with_replacement(range(1, N), 4):
            if sum(c) == N: ps.append(np.sqrt(np.array(c[::-1])/N))
    else:
        rng = np.random.default_rng(int(sys.argv[2]))
        for _ in range(int(sys.argv[3])):
            e = np.sort(rng.exponential(size=4)**rng.uniform(1, 4))[::-1]
            ps.append(np.sqrt(e/e.sum()))
    with Pool(4) as pool:
        res = pool.map(one, ps, chunksize=8)
    json.dump(res, open(sys.argv[-1], "w"))
    from collections import Counter
    print(len(res), Counter((r["n"], tuple(sorted(r["idx"]))) for r in res))

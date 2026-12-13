import numpy as np, sys, json
from multiprocessing import Pool
from collections import Counter
from mixed import config_mixed, all_equilibria
from flat import nodes_indicator

def one(w):
    try:
        a, q = config_mixed(w)
    except AssertionError:
        return dict(w=list(map(float, w)), n=-1, idx=[])
    rmin = np.linalg.norm(a, axis=1).min()
    pts = all_equilibria(a, q, nstart=4500, iters=90, seed=1)
    oth = [(x, ev) for x, ev in pts if np.linalg.norm(x) > 2e-3*rmin]
    return dict(w=list(map(float, w)), n=len(oth), idx=[int((ev < 0).sum()) for x, ev in oth], Q=float(q.sum()),
                node=float(nodes_indicator(a, q)),
                mindet=float(min([abs(np.prod(ev))/np.abs(ev).max()**3 for x, ev in oth], default=0)))

if __name__ == "__main__":
    rng = np.random.default_rng(int(sys.argv[1])); N = int(sys.argv[2])
    ws = []
    for _ in range(N):
        e = 1 + np.exp(rng.uniform(-5, 3, size=3))       # w1..w3 > 1
        ws.append(np.array([e[0], e[1], e[2], 3 - e.sum()]))
    with Pool(4) as pool: res = pool.map(one, ws, chunksize=8)
    json.dump(res, open(sys.argv[3], "w"))
    print(len(res), Counter((r["n"], tuple(sorted(r["idx"]))) for r in res))
    print("Q signs", Counter(np.sign(r.get("Q", 0)) for r in res))

import numpy as np, json, sys
from collections import Counter
from scipy.optimize import least_squares
from multiprocessing import Pool
from sym import build, norm_g, ok

def solve(u0, orders, nfev=250):
    N = max(orders)
    def f(u):
        g, ev = norm_g(u, N); out = [g[m] for m in orders]
        return np.array(out + [0.0]*max(0, 5-len(out)))
    with np.errstate(all='ignore'):
        try: return least_squares(f, u0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=nfev)
        except Exception: return None

def climb(seed):
    rng = np.random.default_rng(seed)
    u = np.concatenate([rng.normal(size=4)*1.5, [rng.normal()*2]]); out = []
    for target in (3, 5, 7, 9, 11):
        orders = list(range(1, target, 2)); best = None
        for attempt in range(5):
            u0 = u if attempt == 0 else u + rng.normal(size=5)*0.03*attempt
            s = solve(u0, orders)
            if s is None or not np.all(np.isfinite(s.x)): continue
            with np.errstate(all='ignore'):
                g, ev = norm_g(s.x, target+2)
                if np.all(np.isfinite(g)) and np.abs([g[m] for m in orders]).max() < 1e-10 and ok(s.x): best = (s.x, g); break
        if best is None: break
        u, g = best; a, x0, q = build(u)
        out.append(dict(K=target, u=u.tolist(), q=q.tolist(), gK=float(g[target]), gnext=float(g[target+2]), signs=''.join('+' if v > 0 else '-' for v in q)))
    return out

if __name__ == "__main__":
    s0, n = int(sys.argv[1]), int(sys.argv[2])
    with Pool(4) as p: res = p.map(climb, range(s0, s0+n), chunksize=2)
    json.dump(res, open(sys.argv[3], 'w'))
    print('reached', sorted(Counter(max([o['K'] for o in r], default=1) for r in res).items()))
    for K in (5, 7, 9, 11):
        c = Counter((o['signs'], '+' if o['gK'] > 0 else '-') for r in res for o in r if o['K'] == K)
        print(' A%d' % K, sorted(c.items()))
    for r in res:
        if r and r[-1]['K'] >= 9:
            o = r[-1]; print('  A%d q' % o['K'], np.round(o['q'], 4), 'g_K %.3g next %.3g' % (o['gK'], o['gnext']), 'u', np.round(o['u'], 4))

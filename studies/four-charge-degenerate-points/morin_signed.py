"""A_k points of four charges with a prescribed sign pattern, via the inverse map.
x0 = sum lam_i a_i with lam_i = s_i e^{b_i} / sum_j s_j e^{b_j};  q_i = lam_i r_i^3 makes x0 an equilibrium."""
import numpy as np, sys, json
from collections import Counter
from scipy.optimize import least_squares
from morin import reduced, hess

def build(z, s):
    a = np.zeros((4, 3)); a[1] = [1, 0, 0]; a[2, :2] = z[0:2]; a[3] = z[2:5]
    b = np.concatenate([[0.0], z[5:8]]); e = s*np.exp(b - b.max()); lam = e/e.sum()
    x0 = lam @ a
    r = np.linalg.norm(x0 - a, axis=1)
    q = lam*r**3; q /= np.abs(q).max()
    return a, x0, q, lam

def scale(a): return 0.25*max(np.linalg.norm(a[i]-a[j]) for i in range(4) for j in range(i))

def residual(z, K, s):
    a, x0, q, lam = build(z, s)
    G0, g, v, lam2 = reduced(x0, a, q, K-1)
    return np.array([g[m]*scale(a)**(m-1)/np.abs(lam2).max() for m in range(1, K)])

def ok(z, s):
    a, x0, q, lam = build(z, s)
    dd = [np.linalg.norm(a[i]-a[j]) for i in range(4) for j in range(i)]
    vol = abs(np.linalg.det(a[1:]-a[0]))/max(dd)**3
    r = np.linalg.norm(x0 - a, axis=1)
    return vol > 1e-4 and min(dd)/max(dd) > 0.02 and np.abs(q).min() > 1e-4 and r.min()/max(dd) > 1e-3 and r.max()/max(dd) < 50 and np.isfinite(q).all()

def climb(args):
    seed, s, Kmax = args; s = np.array(s, float)
    rng = np.random.default_rng(seed)
    z = np.concatenate([rng.normal(size=1)*0.6 + 0.5, np.abs(rng.normal(size=1))*0.6 + 0.3, rng.normal(size=2)*0.6 + 0.4,
                        np.abs(rng.normal(size=1))*0.6 + 0.3, rng.normal(size=3)])
    lo = np.array([-3, 0.05, -3, -3, 0.05, -7, -7, -7.]); hi = np.array([3, 3, 3, 3, 3, 7, 7, 7.])
    out = []
    for K in range(3, Kmax+1):
        best = None
        for attempt in range(4):
            z0 = np.clip(z if attempt == 0 else z + rng.normal(size=8)*0.05*attempt, lo+1e-6, hi-1e-6)
            f = lambda y: np.concatenate([residual(y, K, s), np.zeros(max(0, 8-(K-1)))])
            try: sol = least_squares(f, z0, bounds=(lo, hi), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
            except Exception: continue
            if np.abs(residual(sol.x, K, s)).max() < 1e-9 and ok(sol.x, s): best = sol.x; break
        if best is None: break
        z = best
        a, x0, q, lam = build(z, s); G0, g, v, lam2 = reduced(x0, a, q, K)
        out.append(dict(K=K, z=z.tolist(), gK=float(g[K]*scale(a)**(K-1)/np.abs(lam2).max()), q=q.tolist()))
    return out

if __name__ == "__main__":
    from multiprocessing import Pool
    s = [float(v) for v in sys.argv[1].split(',')]; s0, n = int(sys.argv[2]), int(sys.argv[3])
    with Pool(2) as p: res = p.map(climb, [(i, s, 9) for i in range(s0, s0+n)], chunksize=2)
    json.dump(res, open(sys.argv[4], 'w'))
    print('signs', s, 'reached order', sorted(Counter(max([o['K'] for o in r], default=2) for r in res).items()))
    for K in range(3, 10):
        g = np.array([o['gK'] for r in res for o in r if o['K'] == K])
        if len(g): print('  A%d: %d points, sign + %d, sign - %d, range [%.3g, %.3g]' % (K, len(g), (g > 0).sum(), (g < 0).sum(), g.min(), g.max()))

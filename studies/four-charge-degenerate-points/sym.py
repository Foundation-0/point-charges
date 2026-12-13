"""Mirror-symmetric four-charge configurations: a pair at (0, +-1, 0) with equal charges p, and two charges
B, C in the mirror plane y = 0. The point x0 = (d, 0, 0) lies in the mirror plane. The charge ray (p, qB, qC)
is fixed by the in-plane equilibrium equations. The soft direction is e_y, the reduced function is even in t,
so only g1, g3, g5, ... matter."""
import numpy as np, sys, json
from scipy.optimize import least_squares
from morin import grad_series, hess

def build(u):
    B = np.array([u[0], 0, u[1]]); C = np.array([u[2], 0, u[3]]); d = u[4]
    a = np.array([[0, 1, 0], [0, -1, 0], B, C], float); x0 = np.array([d, 0, 0.])
    D = x0 - a; r = np.linalg.norm(D, axis=1)
    # in-plane equations: p*(D0+D1)/r0^3 + qB*D2/r2^3 + qC*D3/r3^3 = 0 (x and z components)
    M = np.array([(D[0]+D[1])[[0, 2]]/r[0]**3, D[2][[0, 2]]/r[2]**3, D[3][[0, 2]]/r[3]**3]).T      # 2x3
    w = np.cross(M[0], M[1])                         # null vector
    q = np.array([w[0], w[0], w[1], w[2]]); q = q/np.abs(q).max()
    if q[0] < 0: q = -q
    return a, x0, q

def gseries(u, N):
    a, x0, q = build(u)
    G0, H = hess(x0, a, q)
    v = np.array([0, 1, 0.]); g = np.zeros(N+1); g[1] = H[1, 1]
    Ht = H[np.ix_([0, 2], [0, 2])]
    X = np.zeros((3, N+1)); X[:, 0] = x0; X[:, 1] = v
    for m in range(2, N+1):
        R = grad_series(X, a, q, m)[:, m]
        w = -np.linalg.solve(Ht, R[[0, 2]]); X[0, m], X[2, m] = w
        g[m] = R[1]
    ev = np.linalg.eigvalsh(Ht)
    return g, ev, G0

def norm_g(u, N):
    g, ev, G0 = gseries(u, N); a, x0, q = build(u)
    L = np.linalg.norm(x0 - a, axis=1).min()
    return np.array([g[m]*L**(m-1)/np.abs(ev).max() for m in range(N+1)]), ev

def ok(u):
    a, x0, q = build(u)
    dd = [np.linalg.norm(a[i]-a[j]) for i in range(4) for j in range(i)]
    r = np.linalg.norm(x0 - a, axis=1)
    g, ev = norm_g(u, 1)
    return (min(dd)/max(dd) > 0.03 and np.abs(q).min() > 1e-3 and r.min()/max(dd) > 0.03 and r.max()/max(dd) < 30
            and np.abs(ev).min()/np.abs(ev).max() > 1e-3 and abs(q.sum()) > 1e-3)

def solve(u0, orders):
    N = max(orders)
    def f(u):
        g, ev = norm_g(u, N); out = [g[m] for m in orders]
        return np.array(out + [0.0]*max(0, 5-len(out)))
    try: s = least_squares(f, u0, method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=2000)
    except Exception: return None
    return s

if __name__ == "__main__":
    target = int(sys.argv[1]); ntry = int(sys.argv[2]); seed = int(sys.argv[3])
    orders = list(range(1, target, 2))
    rng = np.random.default_rng(seed); sols = []
    for t in range(ntry):
        u0 = np.concatenate([rng.normal(size=4)*1.5, [rng.normal()*2]])
        with np.errstate(all='ignore'):
            s = solve(u0, orders)
            if s is None or not np.all(np.isfinite(s.x)): continue
            g, ev = norm_g(s.x, target+2)
            if np.abs([g[m] for m in orders]).max() < 1e-10 and ok(s.x):
                a, x0, q = build(s.x)
                key = tuple(np.round(np.sort(np.abs(q)), 3))
                sols.append(dict(u=s.x.tolist(), q=q.tolist(), g=g.tolist(), signs=''.join('+' if v > 0 else '-' for v in q)))
    json.dump(sols, open(sys.argv[4], 'w'))
    from collections import Counter
    print('target A%d: %d solutions from %d starts' % (target, len(sols), ntry))
    print(Counter((s['signs'], int(np.sign(s['g'][target]))) for s in sols))
    for s in sols[:8]: print('  q', np.round(s['q'], 4), 'g_%d = %.3g' % (target, s['g'][target]), 'u', np.round(s['u'], 4))

"""Mixed-sign flat family (three positive, one negative): w1,w2,w3 > 1, w4 < 0, sum w = 3.
r_i = sqrt(w_i (w_i - 1)) / |w_i|,  q_i = w_i r_i^3,  u_i.u_j = r_i r_j  (i != j)."""
import numpy as np
from flat import grad_hess

def config_mixed(w):
    w = np.asarray(w, float); assert abs(w.sum() - 3) < 1e-9
    r = np.sqrt(w*(w - 1))/np.abs(w)
    G = np.outer(r, r); np.fill_diagonal(G, 1.0)
    ev, V = np.linalg.eigh(G)
    assert ev[0] > -1e-9 and ev[1] > 1e-9, ev
    U = (V[:, 1:]*np.sqrt(ev[1:])).T            # 3x4
    u = U.T
    return r[:, None]*u, w*r**3

def all_equilibria(a, q, nstart=6000, iters=100, seed=0, tol=1e-9, extra=None):
    rng = np.random.default_rng(seed)
    n = len(q); L = max(np.linalg.norm(a[i]-a[j]) for i in range(n) for j in range(i))
    cen = a.mean(0)
    xs = []
    k = nstart//3
    xs.append(cen + rng.normal(size=(k, 3))*L*np.exp(rng.uniform(-3, 1.5, size=(k, 1))))
    i = rng.integers(0, n, size=k)
    d = rng.normal(size=(k, 3)); d /= np.linalg.norm(d, axis=1)[:, None]
    xs.append(a[i] + d*L*np.exp(rng.uniform(-6, 0.5, size=(k, 1))))
    lam = rng.dirichlet(np.ones(n)*0.6, size=k); xs.append(lam @ a)
    if extra is not None: xs.append(extra)
    x = np.vstack(xs)
    for it in range(iters):
        G, H = grad_hess(x, a, q)
        det = np.linalg.det(H); ok = np.abs(det) > 1e-290
        step = np.zeros_like(x)
        step[ok] = np.linalg.solve(H[ok], G[ok][:, :, None])[:, :, 0]
        dmin = np.linalg.norm(x[:, None, :] - a[None], axis=2).min(1)
        cap = 0.3*dmin
        nn = np.linalg.norm(step, axis=1)
        step *= np.minimum(1, cap/np.maximum(nn, 1e-300))[:, None]
        x = x - step
    G, H = grad_hess(x, a, q)
    dist = np.linalg.norm(x[:, None, :] - a[None], axis=2)
    fs = (np.abs(q)/dist**2).max(1)            # local field scale
    good = (np.linalg.norm(G, axis=1) < tol*fs) & (np.linalg.norm(x-cen, axis=1) < 1e4*L)
    pts = []
    for xi, Hi in zip(x[good], H[good]):
        di = np.linalg.norm(xi - a, axis=1).min()
        if not any(np.linalg.norm(xi - y[0]) < 1e-5*di for y in pts):
            pts.append((xi, np.linalg.eigvalsh(Hi)))
    return pts

if __name__ == "__main__":
    for w in ([2, 2, 2, -3], [1.5, 1.5, 1.5, -1.5], [3, 2, 1.2, -3.2], [1.2, 1.3, 4, -3.5], [5, 3, 1.1, -6.1]):
        a, q = config_mixed(w)
        G, H = grad_hess(np.zeros((1, 3)), a, q)
        pts = all_equilibria(a, q)
        rmin = np.linalg.norm(a, axis=1).min()
        oth = [(x, ev) for x, ev in pts if np.linalg.norm(x) > 2e-3*rmin]
        print(w, 'Q=%.3f' % q.sum(), 'flat resid', np.abs(G).max(), np.abs(H).max(), 'others', len(oth), [int((ev < 0).sum()) for x, ev in oth])

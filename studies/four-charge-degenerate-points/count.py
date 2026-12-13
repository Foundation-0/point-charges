import numpy as np
from flat import grad_hess

def count_nd(a, q, nstart=2000, iters=90, seed=0, exclude=None, rex=0.0):
    """Non-degenerate equilibria of positive charges (inside the hull), strict filters."""
    rng = np.random.default_rng(seed); n = len(q)
    x = rng.dirichlet(np.ones(n)*0.7, size=nstart) @ a
    L = np.linalg.norm(a[:, None]-a[None], axis=2).max()
    for it in range(iters):
        G, H = grad_hess(x, a, q)
        det = np.linalg.det(H); ok = np.abs(det) > 1e-300
        step = np.zeros_like(x); step[ok] = np.linalg.solve(H[ok], G[ok][:, :, None])[:, :, 0]
        dmin = np.linalg.norm(x[:, None]-a[None], axis=2).min(1)
        nn = np.linalg.norm(step, axis=1); step *= np.minimum(1, 0.3*dmin/np.maximum(nn, 1e-300))[:, None]
        x = x - step
    G, H = grad_hess(x, a, q)
    dist = np.linalg.norm(x[:, None]-a[None], axis=2)
    fs = (q/dist**2).max(1)
    ev = np.linalg.eigvalsh(H)
    nd = np.abs(ev).min(1)/np.abs(ev).max(1)
    M = np.vstack([a.T, np.ones(n)]) if n == 4 else None
    good = (np.linalg.norm(G, axis=1) < 1e-11*fs) & (nd > 1e-5)
    if M is not None:
        lam = np.linalg.solve(M, np.vstack([x.T, np.ones(len(x))])).T; good &= (lam > 0).all(1)
    if exclude is not None: good &= np.linalg.norm(x - exclude, axis=1) > rex*L
    pts = []
    for xi, e in zip(x[good], ev[good]):
        if not any(np.linalg.norm(xi - y[0]) < 1e-6*L for y in pts): pts.append((xi, e))
    return pts

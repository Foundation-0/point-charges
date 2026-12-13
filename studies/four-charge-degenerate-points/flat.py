"""Flat family of four positive charges: a point (the origin) where gradient and Hessian of the
Coulomb potential both vanish.  Parametrised by a unit vector p in the positive orthant of S^3:
  w_i = 1 - p_i^2,  r_i = p_i / sqrt(1 - p_i^2),  q_i = w_i r_i^3,  a_i = r_i u_i,
  u_i . u_j = -p_i p_j / sqrt((1-p_i^2)(1-p_j^2)).
"""
import numpy as np

def config(p):
    p = np.asarray(p, float); p = p/np.linalg.norm(p)
    # rows of V: orthonormal basis of the complement of p in R^4
    Q, _ = np.linalg.qr(np.column_stack([p, np.eye(4)[:, :3]]))
    B = Q[:, 1:4]                      # 4x3, columns orthonormal, orthogonal to p
    v = B                              # v_i = row i, |v_i|^2 = 1 - p_i^2
    w = 1 - p**2
    u = v/np.sqrt(w)[:, None]
    r = p/np.sqrt(w)
    q = w*r**3
    a = r[:, None]*u
    return a, q

def grad_hess(x, a, q):
    # x: (m,3)
    d = x[:, None, :] - a[None, :, :]            # m,4,3
    r2 = (d*d).sum(-1); r = np.sqrt(r2)
    g = -(q/(r2*r))[:, :, None]*d                # m,4,3
    G = g.sum(1)
    H = (3*(q/(r2*r2*r))[:, :, None, None]*d[:, :, :, None]*d[:, :, None, :]).sum(1)
    H -= (q/(r2*r)).sum(1)[:, None, None]*np.eye(3)
    return G, H

def equilibria(a, q, nstart=3000, iters=80, seed=0, tol=1e-9):
    rng = np.random.default_rng(seed)
    lam = rng.dirichlet(np.ones(4)*0.7, size=nstart)
    x = lam @ a
    scale = np.linalg.norm(a, axis=1).max()
    for it in range(iters):
        G, H = grad_hess(x, a, q)
        det = np.linalg.det(H)
        ok = np.abs(det) > 1e-300
        step = np.zeros_like(x)
        step[ok] = np.linalg.solve(H[ok], G[ok][:, :, None])[:, :, 0]
        n = np.linalg.norm(step, axis=1)
        cap = 0.1*scale
        step *= np.minimum(1, cap/np.maximum(n, 1e-300))[:, None]
        x = x - step
    G, H = grad_hess(x, a, q)
    # residual relative to field scale
    fs = (q/np.linalg.norm(a, axis=1)**2).max()
    good = np.linalg.norm(G, axis=1) < tol*fs
    # inside hull
    M = np.vstack([a.T, np.ones(4)])
    lam = np.linalg.solve(M, np.vstack([x.T, np.ones(len(x))])).T
    good &= (lam > 0).all(1)
    pts = []
    for xi, Hi in zip(x[good], H[good]):
        if not any(np.linalg.norm(xi - y[0]) < 1e-6*scale for y in pts):
            ev = np.linalg.eigvalsh(Hi)
            pts.append((xi, ev))
    return pts, x

def nodes_indicator(a, q):
    """min over the unit sphere of |grad C| / max |grad C| for the cubic term C at the origin."""
    r = np.linalg.norm(a, axis=1); u = a/r[:, None]; g = q/r**4
    rng = np.random.default_rng(1)
    y = rng.normal(size=(20000, 3)); y /= np.linalg.norm(y, axis=1)[:, None]
    c = y @ u.T                                            # m,4
    gradC = ((g*(15*c**2 - 3)/2)[:, :, None]*u[None]).sum(1) - 3*((g*c).sum(1))[:, None]*y
    n = np.linalg.norm(gradC, axis=1)
    return n.min()/n.max()

if __name__ == "__main__":
    a, q = config([1, 1, 1, 1])
    print(a, q)
    G, H = grad_hess(np.zeros((1, 3)), a, q); print(np.abs(G).max(), np.abs(H).max())
    a, q = config([1, .8, .6, .5]); G, H = grad_hess(np.zeros((1, 3)), a, q); print(np.abs(G).max(), np.abs(H).max(), q)
    pts, _ = equilibria(a, q)
    for x, ev in pts: print(np.round(x, 5), np.round(ev, 5))
    print(nodes_indicator(a, q))

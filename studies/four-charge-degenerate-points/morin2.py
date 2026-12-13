"""A_k points of four positive charges via the inverse map: unknowns are the tetrahedron shape (5) and the
point x0 inside it (3, as softmax barycentric coordinates). The charges are the unique positive ray making
x0 an equilibrium, so the equilibrium equations hold identically and only g_1..g_{K-1} = 0 remain."""
import numpy as np, sys, json
from scipy.optimize import least_squares
from morin import reduced, hess

def build(z):
    a = np.zeros((4, 3)); a[1] = [1, 0, 0]; a[2, :2] = z[0:2]; a[3] = z[2:5]
    b = np.concatenate([[0.0], z[5:8]]); lam = np.exp(b - b.max()); lam /= lam.sum()
    x0 = lam @ a
    d = x0 - a; r = np.linalg.norm(d, axis=1)
    # sum_j q_j d_j / r_j^3 = 0  and  sum lam_j d_j = 0  =>  q_j = lam_j r_j^3
    q = lam*r**3; q /= q.max()
    return a, x0, q, lam

def residual(z, K):
    a, x0, q, lam = build(z)
    G0, g, v, lam2 = reduced(x0, a, q, K-1)
    rho = scale(a)
    ls = np.abs(lam2).max()
    return np.array([g[m]*rho**(m-1)/ls for m in range(1, K)])

def scale(a):
    return 0.25*max(np.linalg.norm(a[i]-a[j]) for i in range(4) for j in range(i))

def info(z):
    a, x0, q, lam = build(z)
    dd = [np.linalg.norm(a[i]-a[j]) for i in range(4) for j in range(i)]
    vol = abs(np.linalg.det(a[1:]-a[0]))/max(dd)**3
    G0, H = hess(x0, a, q)
    return dict(dratio=min(dd)/max(dd), vol=vol, lam_min=lam.min(), q=q, G0=np.abs(G0).max())

def solve(z0, K, bounds=True):
    nres = K - 1
    f = lambda z: np.concatenate([residual(z, K), np.zeros(max(0, 8 - nres))])
    lo = np.array([-3, 0.05, -3, -3, 0.05, -7, -7, -7.]); hi = np.array([3, 3, 3, 3, 3, 7, 7, 7.])
    z0 = np.clip(z0, lo + 1e-6, hi - 1e-6)
    try:
        return least_squares(f, z0, bounds=(lo, hi), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=400)
    except Exception as e:
        return None

def random_start(rng):
    z = np.concatenate([rng.normal(size=1)*0.6 + 0.5, np.abs(rng.normal(size=1))*0.6 + 0.3, rng.normal(size=2)*0.6 + 0.4,
                        np.abs(rng.normal(size=1))*0.6 + 0.3, rng.normal(size=3)])
    return z

if __name__ == "__main__":
    rng = np.random.default_rng(0)
    z = random_start(rng); a, x0, q, lam = build(z); print(info(z))
    s = solve(z, 3); print('A3 cost', s.cost, info(s.x))
    a, x0, q, lam = build(s.x)
    G0, g, v, lam2 = reduced(x0, a, q, 6); print('g', g, 'transverse', lam2)
    for t in (0.01, 0.02):
        B = np.linalg.svd(np.eye(3) - np.outer(v, v))[0][:, :2]; w = np.zeros(2)
        for it in range(30):
            x = x0 + t*v + B@w; G, H = hess(x, a, q); w -= np.linalg.solve(B.T@H@B, B.T@G)
        x = x0 + t*v + B@w; G, H = hess(x, a, q)
        print(t, 'direct', v@G, 'series', sum(g[m]*t**m for m in range(1, 7)))

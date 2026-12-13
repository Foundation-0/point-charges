import numpy as np, sys, json
from scipy.optimize import least_squares
from morin import reduced, unpack, hess, grad_series

def residual(z, K, n=4):
    x0, a, lq = unpack(z, n); q = np.concatenate([[1.0], np.exp(lq)])
    G0, g, v, lam = reduced(x0, a, q, K-1)
    rho = np.linalg.norm(x0 - a, axis=1).min()
    fs = (q/np.linalg.norm(x0 - a, axis=1)**2).max()
    ls = np.abs(lam).max()
    res = list(G0/fs) + [g[m]*rho**(m-1)/ls for m in range(1, K)]
    return np.array(res)

def sane(z, n=4):
    x0, a, lq = unpack(z, n); q = np.concatenate([[1.0], np.exp(lq)])
    dmin = min(np.linalg.norm(a[i]-a[j]) for i in range(n) for j in range(i))
    dmax = max(np.linalg.norm(a[i]-a[j]) for i in range(n) for j in range(i))
    rho = np.linalg.norm(x0 - a, axis=1)
    G0, H = hess(x0, a, q); ev = np.linalg.eigvalsh(H); ev = ev[np.argsort(np.abs(ev))]
    vol = abs(np.linalg.det(a[1:4]-a[0]))/dmax**3
    return dict(dmin=dmin/dmax, rho=rho.min()/dmax, qr=q.max()/q.min(), tr=abs(ev[1])/np.abs(ev).max() if np.abs(ev).max() > 0 else 0, vol=vol,
                flat=np.abs(ev).max()*rho.min()**3/q.max())

def solve(z0, K, n=4):
    nres = 3 + K - 1
    f = lambda z: np.concatenate([residual(z, K, n), np.zeros(max(0, len(z0) - nres))])
    try:
        s = least_squares(f, z0, method='lm', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=3000)
    except Exception as e:
        return None
    return s

def random_start(rng, n=4):
    a = rng.normal(size=(n, 3))
    # gauge
    a -= a[0]; L = np.linalg.norm(a[1]); e1 = a[1]/L
    e2 = a[2] - (a[2]@e1)*e1; e2 /= np.linalg.norm(e2); e3 = np.cross(e1, e2)
    a = a @ np.array([e1, e2, e3]).T / L
    lq = rng.normal(size=n-1)*0.8
    lam = rng.dirichlet(np.ones(n)); x0 = lam @ a
    return np.concatenate([x0, a[2, :2], a[3:].ravel(), lq])

if __name__ == "__main__":
    # validation of the series
    rng = np.random.default_rng(0)
    z = random_start(rng); x0, a, lq = unpack(z); q = np.concatenate([[1.0], np.exp(lq)])
    s = solve(z, 3)
    print('A3 solve', s.cost, sane(s.x))
    x0, a, lq = unpack(s.x); q = np.concatenate([[1.0], np.exp(lq)])
    G0, g, v, lam = reduced(x0, a, q, 6)
    print('g', g)
    # direct check: Newton onto the curve at parameter t
    from morin import smul
    for t in (0.01, 0.02):
        B = np.linalg.svd(np.eye(3) - np.outer(v, v))[0][:, :2]
        w = np.zeros(2)
        for it in range(30):
            x = x0 + t*v + B@w; G, H = hess(x, a, q)
            w -= np.linalg.solve(B.T@H@B, B.T@G)
        x = x0 + t*v + B@w; G, H = hess(x, a, q)
        print(t, 'direct v.grad', v@G, 'series', sum(g[m]*t**m for m in range(1, 7)))

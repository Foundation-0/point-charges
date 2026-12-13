"""Search for 'order-d points': n charges such that the potential minus its value at the origin is O(|x|^d).
Signs are fixed per run. Residuals: derivative tensors of orders 1..d-1 at the origin, each normalised."""
import numpy as np, sys, itertools
from scipy.optimize import least_squares

_X = {}
def _dirs(l):
    if l not in _X:
        rng = np.random.default_rng(1000 + l); x = rng.normal(size=(2*l + 3, 3)); _X[l] = x/np.linalg.norm(x, axis=1)[:, None]
    return _X[l]

def tensors(a, q, lmax):
    """Harmonic moments of orders 1..lmax at the origin: sum_i q_i r_i^-(l+1) P_l(u_i . x) at 2l+3 fixed
    generic unit vectors x (these values vanish iff the degree-l Taylor term of the potential vanishes).
    Each block is normalised by sum |q_i| r_i^-(l+1)."""
    from numpy.polynomial import legendre as L
    r = np.linalg.norm(a, axis=1); u = a/r[:, None]
    out = []
    for l in range(1, lmax+1):
        wgt = q/r**(l+1); c = np.zeros(l+1); c[l] = 1
        out.append((L.legval(_dirs(l) @ u.T, c) @ wgt)/np.abs(wgt).sum())
    return np.concatenate(out)

def unpack(z, n, signs):
    a = z[:3*n].reshape(n, 3)
    q = signs*np.exp(z[3*n:])
    return a, q

def resid(z, n, signs, lmax):
    a, q = unpack(z, n, signs)
    r = np.linalg.norm(a, axis=1)
    pen = [np.log(r).mean(), np.log(np.abs(q)).mean()]          # fix the two scales
    out = np.concatenate([tensors(a, q, lmax), pen])
    return np.concatenate([out, np.zeros(max(0, len(z)-len(out)))])

def search(n, signs, lmax, tries, seed):
    rng = np.random.default_rng(seed); sols = []
    for t in range(tries):
        a0 = rng.normal(size=(n, 3)); a0 /= np.linalg.norm(a0, axis=1)[:, None]; a0 *= np.exp(rng.normal(size=(n, 1))*0.4)
        z0 = np.concatenate([a0.ravel(), rng.normal(size=n)*0.5])
        s = least_squares(resid, z0, args=(n, signs, lmax), method='lm', xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=4000)
        if np.abs(s.fun).max() < 1e-10:
            a, q = unpack(s.x, n, signs); r = np.linalg.norm(a, axis=1)
            dmin = min(np.linalg.norm(a[i]-a[j]) for i in range(n) for j in range(i))
            if dmin > 1e-3 and r.max()/r.min() < 1e3 and np.abs(q).max()/np.abs(q).min() < 1e6:
                sols.append((a, q))
    return sols

if __name__ == "__main__":
    n = int(sys.argv[1]); lmax = int(sys.argv[2]); tries = int(sys.argv[3])
    for neg in range(0, n//2+1):
        signs = np.array([1.0]*(n-neg) + [-1.0]*neg)
        sols = search(n, signs, lmax, tries, 0)
        print('n', n, 'negatives', neg, 'order', lmax+1, 'solutions', len(sols), flush=True)
        seen = []
        for a, q in sols:
            key = tuple(np.round(np.sort(np.linalg.norm(a, axis=1)), 4))
            if key not in seen:
                seen.append(key); print('   radii', key, 'q', np.round(q, 4))
            if len(seen) > 5: break

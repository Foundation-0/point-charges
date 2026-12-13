"""Maximise the number of real critical points of p = F4 + c3 + c2 + c1 (all harmonic) over c1, c2, c3."""
import numpy as np, json, sys, itertools
from quartic import taylor_grad

EXP = [e for d in range(0, 5) for e in itertools.product(range(d+1), repeat=3) if sum(e) == d]   # 35 monomials
EXPA = np.array(EXP)
def monos(y): return np.prod(y[:, None, :]**EXPA[None], axis=2)
def fit(Vfun, rng):
    y = rng.normal(size=(400, 3)); A = monos(y); c, *_ = np.linalg.lstsq(A, Vfun(y), rcond=None); return c

def deriv_tables():
    idx = {e: i for i, e in enumerate(EXP)}
    D = np.zeros((3, 35, 35))
    for i, e in enumerate(EXP):
        for k in range(3):
            if e[k] > 0:
                f = list(e); f[k] -= 1; D[k, idx[tuple(f)], i] = e[k]
    return D
D = deriv_tables()

class Model:
    def __init__(self, a, q, seed=0):
        rng = np.random.default_rng(seed)
        self.c4 = fit(taylor_grad(a, q, 4)[0], rng)
        self.basis = []
        for l in (1, 2, 3):
            for j in range(2*l+1):
                v = rng.normal(size=(1, 3)); v /= np.linalg.norm(v)
                self.basis.append(fit(taylor_grad(v, np.array([1.0]), l)[0], rng))
        self.basis = np.array(self.basis)                       # 15 x 35
    def coeffs(self, beta): return self.c4 + beta @ self.basis
    def roots(self, beta, nstart=1500, seed=0, scale=None):
        c = self.coeffs(beta); gc = np.einsum('kij,j->ki', D, c); hc = np.einsum('kij,lj->kli', D, gc)
        rng = np.random.default_rng(seed)
        s = scale if scale is not None else 1.0
        x = rng.normal(size=(nstart, 3))*s*np.exp(rng.uniform(-2, 1.2, size=(nstart, 1)))
        for it in range(60):
            m = monos(x); G = m @ gc.T; H = np.einsum('ni,kli->nkl', m, hc)
            det = np.linalg.det(H); ok = np.abs(det) > 1e-300
            step = np.zeros_like(x); step[ok] = np.linalg.solve(H[ok], G[ok][:, :, None])[:, :, 0]
            nn = np.linalg.norm(step, axis=1); step *= np.minimum(1, 2*s/np.maximum(nn, 1e-300))[:, None]
            x = x - step
        m = monos(x); G = m @ gc.T; H = np.einsum('ni,kli->nkl', m, hc)
        ev = np.linalg.eigvalsh(H)
        good = (np.linalg.norm(G, axis=1) < 1e-9*(1 + np.abs(ev).max(1))) & (np.abs(ev).min(1) > 1e-7*np.abs(ev).max(1)) & (np.linalg.norm(x, axis=1) < 60*s)
        pts = []
        for xi, e in zip(x[good], ev[good]):
            if not any(np.linalg.norm(xi - y[0]) < 1e-6*(1 + np.linalg.norm(xi)) for y in pts): pts.append((xi, e))
        return pts

def climb(model, rng, iters=400, verbose=False):
    beta = rng.normal(size=15)*np.repeat([1.0, 1.0, 1.0], [3, 5, 7]); best = len(model.roots(beta))
    sig = 0.3
    for it in range(iters):
        tr = beta + rng.normal(size=15)*sig*rng.choice([0.1, 0.3, 1.0])
        n = len(model.roots(tr, seed=it))
        if n >= best:
            if n > best and verbose: print('   it', it, 'count', n, flush=True)
            beta, best = tr, n
    return beta, best

if __name__ == "__main__":
    sols = json.load(open(sys.argv[1])); k = int(sys.argv[2]); s = sols[k]
    a = np.array(s['a']); q = np.array(s['q']); model = Model(a, q)
    rng = np.random.default_rng(int(sys.argv[3]))
    pts = model.roots(rng.normal(size=15))
    print('sample: real critical points', len(pts), 'degree (index-2 minus index-1):', sum(1 if (e < 0).sum() == 2 else -1 for x, e in pts))
    overall = 0
    for rep in range(int(sys.argv[4])):
        beta, best = climb(model, rng, iters=int(sys.argv[5]))
        pts = model.roots(beta, nstart=6000, seed=99)
        print('restart', rep, 'best count', best, 'recount with 6000 starts', len(pts), flush=True)
        if len(pts) > overall: overall = len(pts); json.dump(dict(beta=beta.tolist(), count=len(pts)), open('realcount_best_%d.json' % k, 'w'))
    print('overall best', overall)

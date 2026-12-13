"""Twelve equal charges at the vertices of an icosahedron: the potential at the centre is flat to fifth order,
so the centre counts 125 times. Search for lower-order harmonic terms (invariant under a chosen subgroup)
that make as many of the 125 real as possible. For positive charges the total number of balance points is
2*m1 + n - 1, where m1 counts balance points of index 1, so m1 is what matters."""
import numpy as np, itertools, json, sys
from quartic import taylor_grad

DEG = 6
EXP = np.array([e for d in range(0, DEG+1) for e in itertools.product(range(d+1), repeat=3) if sum(e) == d])
NM = len(EXP)
def monos(y):
    p = np.ones((len(y), 3, DEG+1))
    for k in range(1, DEG+1): p[:, :, k] = p[:, :, k-1]*y
    return p[:, 0, EXP[:, 0]]*p[:, 1, EXP[:, 1]]*p[:, 2, EXP[:, 2]]
IDX = {tuple(e): i for i, e in enumerate(EXP)}
Dm = np.zeros((3, NM, NM))
for i, e in enumerate(EXP):
    for k in range(3):
        if e[k] > 0:
            f = list(e); f[k] -= 1; Dm[k, IDX[tuple(f)], i] = e[k]
_rng = np.random.default_rng(12345); _Y = _rng.normal(size=(600, 3)); _A = monos(_Y); _Ainv = np.linalg.pinv(_A)
def fit(V): return _Ainv @ V(_Y)

phi = (1+5**.5)/2
ICO = np.array([[0, s1, s2*phi] for s1 in (1, -1) for s2 in (1, -1)] + [[s1, s2*phi, 0] for s1 in (1, -1) for s2 in (1, -1)]
               + [[s2*phi, 0, s1] for s1 in (1, -1) for s2 in (1, -1)], float)
ICO /= np.linalg.norm(ICO[0])

def rot(axis, ang):
    axis = axis/np.linalg.norm(axis); K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
    return np.eye(3) + np.sin(ang)*K + (1-np.cos(ang))*K@K
def refl(nrm):
    nrm = nrm/np.linalg.norm(nrm); return np.eye(3) - 2*np.outer(nrm, nrm)
def closure(gens):
    G = [np.eye(3)]; changed = True
    while changed:
        changed = False
        for g in list(G):
            for h in gens:
                m = g@h
                if not any(np.allclose(m, k, atol=1e-9) for k in G): G.append(m); changed = True
    return G

def group(name):
    v = ICO[0]                                  # a vertex: five-fold axis
    f = ICO[0] + ICO[4] + ICO[8]                # try a face centre: find three mutually adjacent vertices
    d = np.linalg.norm(ICO[:, None]-ICO[None], axis=2); e = np.sort(d[0])[1]
    adj = [(i, j, k) for i in range(12) for j in range(i) for k in range(j) if abs(d[i, j]-e) < 1e-9 and abs(d[i, k]-e) < 1e-9 and abs(d[j, k]-e) < 1e-9]
    i, j, k = adj[0]; f = ICO[i] + ICO[j] + ICO[k]
    mid = ICO[i] + ICO[j]                       # edge midpoint: two-fold axis
    if name == 'C5v': return closure([rot(v, 2*np.pi/5), refl(np.cross(v, ICO[[n for n in range(12) if abs(d[0, n]-e) < 1e-9][0]]))])
    if name == 'C5': return closure([rot(v, 2*np.pi/5)])
    if name == 'C3v': return closure([rot(f, 2*np.pi/3), refl(np.cross(f, ICO[i]))])
    if name == 'C3': return closure([rot(f, 2*np.pi/3)])
    if name == 'C2v': return closure([rot(mid, np.pi), refl(ICO[i]-ICO[j])])
    if name == 'C2': return closure([rot(mid, np.pi)])
    if name == 'D5': return closure([rot(v, 2*np.pi/5), rot(np.cross(v, ICO[[n for n in range(12) if abs(d[0, n]-e) < 1e-9][0]]), np.pi)])
    if name == 'D3': return closure([rot(f, 2*np.pi/3), rot(np.cross(f, ICO[i]), np.pi)])
    if name == 'C1': return [np.eye(3)]
    raise ValueError(name)

def invariant_basis(G, rng):
    B = []
    for l in range(1, DEG):
        C = []
        for t in range(3*(2*l+1)):
            v = rng.normal(size=3); v /= np.linalg.norm(v)
            nodes = np.array([g@v for g in G])
            C.append(fit(taylor_grad(nodes, np.ones(len(G)), l)[0]))
        C = np.array(C); u, s, vt = np.linalg.svd(C, full_matrices=False)
        for k in range(len(s)):
            if s[k] > 1e-8*max(s[0], 1e-300) and s[k] > 1e-9: B.append((l, vt[k]))
    return B

class Model:
    def __init__(self, gname, seed=0):
        self.G = group(gname)
        # check the group fixes the icosahedron
        for g in self.G:
            P = ICO@g.T
            assert all(np.min(np.linalg.norm(ICO - p, axis=1)) < 1e-9 for p in P), 'group does not preserve icosahedron'
        self.c6 = fit(taylor_grad(ICO, np.ones(12), 6)[0])
        self.B = invariant_basis(self.G, np.random.default_rng(seed))
        self.deg = np.array([l for l, c in self.B]); self.basis = np.array([c for l, c in self.B])
    def roots(self, beta, nstart=4000, seed=0, R=2.0):
        c = self.c6 + beta @ self.basis
        gc = np.einsum('kij,j->ki', Dm, c); hc = np.einsum('kij,lj->kli', Dm, gc)
        rng = np.random.default_rng(seed)
        x = rng.normal(size=(nstart, 3)); x *= (R*rng.uniform(0, 1, size=(nstart, 1))**(1/3)*1.3)/np.linalg.norm(x, axis=1)[:, None]
        for it in range(50):
            m = monos(x); Gd = m @ gc.T; H = np.einsum('ni,kli->nkl', m, hc)
            det = np.linalg.det(H); ok = np.abs(det) > 1e-300
            step = np.zeros_like(x); step[ok] = np.linalg.solve(H[ok], Gd[ok][:, :, None])[:, :, 0]
            nn = np.linalg.norm(step, axis=1); step *= np.minimum(1, 0.5*R/np.maximum(nn, 1e-300))[:, None]
            x = x - step
        m = monos(x); Gd = m @ gc.T; H = np.einsum('ni,kli->nkl', m, hc); ev = np.linalg.eigvalsh(H)
        good = (np.linalg.norm(Gd, axis=1) < 1e-9*(1e-3 + np.abs(ev).max(1))) & (np.abs(ev).min(1) > 1e-6*np.abs(ev).max(1)) & (np.linalg.norm(x, axis=1) < 6*R)
        xg = x[good]; evg = ev[good]
        if len(xg) == 0: return xg, evg
        key = np.round(xg/(1e-5*R)).astype(np.int64); _, first = np.unique(key, axis=0, return_index=True)
        xs, es = xg[first], evg[first]
        keep = []
        for i in range(len(xs)):
            if not any(np.linalg.norm(xs[i]-xs[j]) < 1e-4*R for j in keep): keep.append(i)
        return xs[keep], es[keep]
    def score(self, beta, **kw):
        xs, es = self.roots(beta, **kw); idx = (es < 0).sum(1)
        return len(xs), int((idx == 1).sum()), int((idx == 2).sum())

if __name__ == "__main__":
    gname, seed, restarts, iters = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    M = Model(gname); rng = np.random.default_rng(seed)
    print(gname, 'order', len(M.G), 'invariant lower-order terms per degree:', {l: int((M.deg == l).sum()) for l in range(1, 6)}, flush=True)
    overall = (0, 0, 0, None)
    for rep in range(restarts):
        eps = np.exp(rng.uniform(-1.5, 0.3)); beta = rng.normal(size=len(M.deg))*eps**(6-M.deg)
        best = M.score(beta, nstart=2500)
        for it in range(iters):
            tr = beta*(1 + rng.normal(size=len(beta))*rng.choice([0.03, 0.1, 0.3])) + rng.normal(size=len(beta))*eps**(6-M.deg)*rng.choice([0, 0.05])
            sc = M.score(tr, nstart=2500, seed=it)
            if sc[1] > best[1] or (sc[1] == best[1] and sc[0] >= best[0]): beta, best = tr, sc
        chk = M.score(beta, nstart=12000, seed=777)
        print('restart', rep, 'best (total, index-1, index-2)', best, 'recount', chk, flush=True)
        if chk[1] > overall[1] or (chk[1] == overall[1] and chk[0] > overall[0]):
            overall = (*chk, beta.tolist()); json.dump(dict(group=gname, beta=beta.tolist(), count=chk), open('sextic_%s_%d.json' % (gname, seed), 'w'))
    print('overall', overall[:3])

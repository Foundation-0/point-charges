"""Symmetric positive 'order-5 points': charges on rings (regular m-gons about the z-axis) and on the axis,
such that all derivatives of the potential at the origin of orders 1..4 vanish."""
import numpy as np, sys, json
from scipy.optimize import least_squares
from design import tensors

def build(z, rings, m, naxial):
    """rings: list of twist flags (0 or 1: rotated by pi/m). z = per ring (log rho, zc, log q), per axial (h, log q)."""
    a = []; q = []; k = 0
    for tw in rings:
        rho, zc, lq = np.exp(z[k]), z[k+1], z[k+2]; k += 3
        for j in range(m):
            phi = 2*np.pi*j/m + tw*np.pi/m
            a.append([rho*np.cos(phi), rho*np.sin(phi), zc]); q.append(np.exp(lq))
    for i in range(naxial):
        h, lq = z[k], z[k+1]; k += 2
        a.append([0, 0, h]); q.append(np.exp(lq))
    return np.array(a), np.array(q)

def resid(z, rings, m, naxial, lmax):
    a, q = build(z, rings, m, naxial)
    r = np.linalg.norm(a, axis=1)
    t = tensors(a, q, lmax)
    return np.concatenate([t, [np.log(r).mean(), np.log(q).mean()]])

def search(rings, m, naxial, lmax=4, tries=200, seed=0):
    rng = np.random.default_rng(seed); nz = 3*len(rings) + 2*naxial; sols = []; best = 1e9
    for t in range(tries):
        z0 = []
        for tw in rings: z0 += [rng.normal()*0.4, rng.normal()*0.8, rng.normal()*0.8]
        for i in range(naxial): z0 += [rng.normal()*1.2, rng.normal()*0.8]
        z0 = np.array(z0)
        try: s = least_squares(resid, z0, args=(rings, m, naxial, lmax), xtol=1e-15, ftol=1e-15, gtol=1e-15, max_nfev=600)
        except Exception: continue
        a, q = build(s.x, rings, m, naxial); r = np.linalg.norm(a, axis=1)
        dmin = min(np.linalg.norm(a[i]-a[j]) for i in range(len(q)) for j in range(i))
        res = np.abs(tensors(a, q, lmax)).max()
        sane = dmin > 0.02*r.max() and r.max()/r.min() < 50 and q.max()/q.min() < 1e4
        if sane: best = min(best, res)
        if res < 1e-11 and sane: sols.append(dict(z=s.x.tolist(), a=a.tolist(), q=q.tolist()))
    return sols, best

if __name__ == "__main__":
    for name, rings, m, nax in [("C3v 7: two triangles (aligned) + 1 axial", [0, 0], 3, 1), ("C3v 7: two triangles (twisted) + 1 axial", [0, 1], 3, 1),
                                ("C3v 8: two triangles (twisted) + 2 axial", [0, 1], 3, 2), ("C3v 8: two triangles (aligned) + 2 axial", [0, 0], 3, 2),
                                ("C5v 7: pentagon + 2 axial", [0], 5, 2), ("C5v 6: pentagon + 1 axial", [0], 5, 1),
                                ("C4v 8: two squares (twisted)", [0, 1], 4, 0), ("C4v 6: square + 2 axial", [0], 4, 2),
                                ("C3v 9 (control): three triangles, middle one twisted", [0, 1, 0], 3, 0)]:
        sols, best = search(rings, m, nax, tries=150)
        print(name, '| solutions', len(sols), '| best sane residual %.1e' % best, flush=True)
        if sols:
            json.dump(sols, open('symdesign_%s.json' % name.split(':')[0].replace(' ', '_'), 'w'))
            for s in sols[:3]:
                a = np.array(s['a']); q = np.array(s['q'])
                print('    q', np.round(q/q.max(), 4), 'z', np.round(a[:, 2], 4), 'rho', np.round(np.hypot(a[:, 0], a[:, 1]), 4))

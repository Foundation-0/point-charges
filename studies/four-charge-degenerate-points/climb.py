import numpy as np, sys, json
from collections import Counter
from morin2 import build, residual, info, solve, random_start, scale
from morin import reduced

def climb(seed, Kmax=9):
    rng = np.random.default_rng(seed); z = random_start(rng); out = []
    for K in range(3, Kmax+1):
        best = None
        for attempt in range(4):
            z0 = z if attempt == 0 else z + rng.normal(size=8)*0.05*attempt
            s = solve(z0, K)
            if s is None: continue
            r = np.abs(residual(s.x, K)).max(); i = info(s.x)
            if r < 1e-9 and i['vol'] > 1e-4 and i['lam_min'] > 1e-4 and i['dratio'] > 0.02 and i['q'].min() > 1e-4:
                best = s.x; break
        if best is None: break
        z = best
        a, x0, q, lam = build(z); G0, g, v, lam2 = reduced(x0, a, q, K)
        rho = scale(a)
        out.append(dict(K=K, z=z.tolist(), gK=float(g[K]*rho**(K-1)/np.abs(lam2).max()), vol=float(info(z)['vol']), lam_min=float(info(z)['lam_min']),
                        q=build(z)[2].tolist()))
    return out

if __name__ == "__main__":
    from multiprocessing import Pool
    s0, n = int(sys.argv[1]), int(sys.argv[2])
    with Pool(int(sys.argv[4]) if len(sys.argv) > 4 else 4) as p: res = p.map(climb, range(s0, s0+n), chunksize=2)
    json.dump(res, open(sys.argv[3], 'w'))
    print('reached order', sorted(Counter(max([o['K'] for o in r], default=2) for r in res).items()))
    for r in res:
        if r and r[-1]['K'] >= 7:
            print([ (o['K'], '%+.2e' % o['gK']) for o in r[-3:]], 'vol %.3g lam_min %.3g' % (r[-1]['vol'], r[-1]['lam_min']), np.round(r[-1]['q'], 4))

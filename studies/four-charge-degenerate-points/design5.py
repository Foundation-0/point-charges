import numpy as np, sys, json
from scipy.optimize import least_squares
from design import tensors, unpack, resid
n, lmax, tries, neg, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
signs = np.array([1.0]*(n-neg) + [-1.0]*neg)
rng = np.random.default_rng(seed); sols = []; best = 1e9
for t in range(tries):
    a0 = rng.normal(size=(n, 3)); a0 /= np.linalg.norm(a0, axis=1)[:, None]; a0 *= np.exp(rng.normal(size=(n, 1))*0.5)
    z0 = np.concatenate([a0.ravel(), rng.normal(size=n)*0.7])
    s = least_squares(resid, z0, args=(n, signs, lmax), method='lm', xtol=1e-14, ftol=1e-14, gtol=1e-14, max_nfev=1500)
    m = np.abs(s.fun).max(); 
    a, q = unpack(s.x, n, signs); r = np.linalg.norm(a, axis=1)
    dmin = min(np.linalg.norm(a[i]-a[j]) for i in range(n) for j in range(i))
    sane = dmin > 1e-2 and r.max()/r.min() < 100 and np.abs(q).max()/np.abs(q).min() < 1e4
    if sane: best = min(best, m)
    if m < 1e-10 and sane:
        sols.append(dict(a=a.tolist(), q=q.tolist()))
        print('SOL try', t, 'radii', np.round(np.sort(r), 4), 'q', np.round(q, 4), flush=True)
print('n', n, 'order', lmax+1, 'negatives', neg, 'tries', tries, 'solutions', len(sols), 'best sane residual %.2e' % best, flush=True)
json.dump(sols, open('design_n%d_o%d_neg%d_s%d.json' % (n, lmax+1, neg, seed), 'w'))

import numpy as np, json
from sym import build, norm_g, ok
from sym_climb import solve
res = json.load(open('symc0.json'))
seeds = [np.array(r[-1]['u']) for r in res if r and r[-1]['K'] == 7]
rng = np.random.default_rng(5)
# explore the two-parameter family of order-7 points by random walk, recording g7
best = []
for u in seeds:
    cur = u.copy(); g, ev = norm_g(cur, 9); print('seed', np.round(cur, 4), 'q', np.round(build(cur)[2], 4), 'g7 %.4g g9 %.4g' % (g[7], g[9]))
    for step in range(150):
        trial = cur + rng.normal(size=5)*0.05
        s = solve(trial, [1, 3, 5], nfev=150)
        if s is None or not np.all(np.isfinite(s.x)): continue
        with np.errstate(all='ignore'):
            g2, ev2 = norm_g(s.x, 9)
            if not (np.all(np.isfinite(g2)) and np.abs(g2[[1, 3, 5]]).max() < 1e-10 and ok(s.x)): continue
        if abs(g2[7]) < abs(g[7]) or (g2[7] > 0):          # move toward g7 = 0
            cur, g = s.x, g2
            if g[7] > 0: print('  sign change of g7 at step', step, 'g7 %.4g' % g[7]); break
    print(' end: u', np.round(cur, 5), 'q', np.round(build(cur)[2], 5), 'g7 %.4g g9 %.4g' % (g[7], g[9]), 'ok', ok(cur))
    best.append(cur.tolist())
    s = solve(cur, [1, 3, 5, 7], nfev=600)
    if s is not None:
        with np.errstate(all='ignore'): g3, ev3 = norm_g(s.x, 11)
        print(' order-9 solve: resid %.2e' % np.abs(g3[[1, 3, 5, 7]]).max(), 'ok', ok(s.x), 'q', np.round(build(s.x)[2], 5), 'g9 %.4g g11 %.4g' % (g3[9], g3[11]), 'u', np.round(s.x, 5))
        best.append(s.x.tolist())
json.dump(best, open('sym_push.json', 'w'))

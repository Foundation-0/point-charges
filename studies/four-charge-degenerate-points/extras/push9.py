import json, numpy as np, sys
from scipy.optimize import least_squares
from morin_signed import build, residual, scale, ok
from morin import reduced
s=np.array([1,1,1,-1.])
res=json.load(open('sg_31.json'))
seed=[np.array(r[-1]['z']) for r in res if r and r[-1]['K']==7][0]
def show(z,tag):
    a,x0,q,lam=build(z,s); G0,g,v,lam2=reduced(x0,a,q,10)
    dd=max(np.linalg.norm(a[i]-a[j]) for i in range(4) for j in range(i))
    print(tag,'q',np.round(q,5),'Q %.4f'%q.sum(),'dist/size',np.round(np.linalg.norm(x0-a,axis=1)/dd,3),'ok',ok(z,s))
    print('   g:',['%.1e'%(g[m]*scale(a)**(m-1)/np.abs(lam2).max()) for m in range(1,11)])
show(seed,'seed A7')
rng=np.random.default_rng(0)
found=[]
for K in (8,9):
    for t in range(40):
        z0=seed+rng.normal(size=8)*(0 if t==0 else 0.02*(1+t//8))
        f=lambda y: np.concatenate([residual(y,K,s),np.zeros(max(0,8-(K-1)))])
        try: sol=least_squares(f,z0,method='lm',xtol=1e-15,ftol=1e-15,gtol=1e-15,max_nfev=4000)
        except Exception as e: continue
        r=np.abs(residual(sol.x,K,s)).max()
        if r<1e-10 and ok(sol.x,s):
            found.append((K,sol.x)); show(sol.x,'A%d found (try %d, resid %.1e)'%(K,t,r)); 
            if K==8: seed=sol.x
            break
    else: print('A%d: no solution from 40 tries'%K)
json.dump([(K,z.tolist()) for K,z in found],open('push9.json','w'))

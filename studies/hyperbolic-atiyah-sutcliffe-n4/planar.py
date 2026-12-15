"""Exact strictness checks for tied convex endpoints and one collinear triple."""
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

def check(ok, reason):
    if not ok:
        raise ArithmeticError(reason)

conv = run_path(str(Path(__file__).with_name('verify_convex_c3.py')))
orders = list(conv['orders'](False))
check(len(orders) == 16, 'order enumeration')
# Put every potentially tied adjacent finite pair at the same coordinate.
# A pair of edges sharing a vertex cannot tie in a convex quadrilateral.
counts = []
for order in orders:
    finite = order[1:]
    coords = [0]
    for i,j in zip(finite,finite[1:]):
        coords.append(coords[-1]+int(bool(set(i)&set(j))))
    lifts = {order[0]:(0,1), **{e:(1,z) for e,z in zip(finite,coords)}}
    def det(S):
        rows = []
        for i in S:
            row = [1]
            for j in S:
                if i != j:
                    x,y = lifts[i+j]
                    row = [x*a+y*b for a,b in zip(row+[0],[0]+row)]
            rows.append(row)
        result = 0
        for perm in permutations(range(len(S))):
            value = (-1)**sum(a>b for a,b in combinations(perm,2))
            for row,k in zip(rows,perm):
                value *= row[k]
            result += value
        return result
    faces = 1
    for sub in combinations('1234',3):
        faces *= det(sub)
    counts.append(det('1234')**2-faces)
print('convex specialization',counts)
check(min(counts)>0,'tied endpoints')

# k=3 vertical points with u1>u2>u3, 0<v1<v2<v3.
add,mul = conv['add'],conv['mult']
a,b,c,d,e,f = [{16**i:1} for i in range(6)]
u = [add(add(a,b),c),add(b,c),c]
v = [d,add(d,e),add(add(d,e),f)]
def numerator(ids):
    coeff = [{0:1}]
    for i in ids:
        coeff = [add(x,mul(v[i],y)) for x,y in zip(coeff+[{}],[{}]+coeff)]
    ans, prefix = {},{0:1}
    for i in range(len(ids)+1):
        ans = add(ans,mul(prefix,coeff[-i-1]))
        if i<len(ids):
            prefix = mul(prefix,u[ids[i]])
    return ans
n = numerator(range(3))
faces = {0:1}
for pair in combinations(range(3),2):
    faces = mul(faces,numerator(pair))
gap = add(mul(n,n),faces,-1)
check(gap and min(gap.values())>0,'axis gap')
print('axis gap support, min, max',len(gap),min(gap.values()),max(gap.values()),'PASS')

"""Circular-order tests in the projective line, using sparse integer polynomials."""
from itertools import combinations, permutations


def check(ok, info):
    if not ok:
        raise ArithmeticError(info)


def orders(interior):
    # From a counterclockwise triple to its cyclic list of incoming endpoints.
    cycles = []
    for i,j,k in combinations('1234', 3):
        if interior and (i,j,k) == ('1','3','4'):
            i,j = j,i
        cycles.append([j+i,k+i,k+j,i+j,i+k,j+k])
    def valid(L):
        for cyc in cycles:
            z = [cyc.index(e) for e in L if e in cyc]
            if sum(a>b for a,b in zip(z,z[1:]+z[:1])) > 1:
                return False
        return True
    def gen(L):
        if len(L)==12:
            yield L
            return
        for e in sorted(set(sum(cycles, []))-set(L)):
            if valid(L+[e]):
                yield from gen(L+[e])
    yield from gen(['21'])


def mult(a,b):
    r = {}
    for x,u in a.items():
        for y,v in b.items():
            r[x+y] = r.get(x+y,0)+u*v
    return {k:v for k,v in r.items() if v}


def add(a,b,sgn=1):
    r = dict(a)
    for x,u in b.items():
        r[x] = r.get(x,0)+sgn*u
    return {k:v for k,v in r.items() if v}


def calc(order):
    # Infinity for first, zero for second, cumulative gaps thereafter.
    def row(i,S):
        P = [{0:1}]
        for j in S:
            if i==j:
                continue
            h = order.index(i+j)
            if h==0:
                P = [{}]+P
            else:
                t = {16**a:1 for a in range(h-1)}
                P = [add(b,mult(t,a)) for a,b in zip([{}]+P,P+[{}])]
        return P
    def det(S):
        R = [row(i,S) for i in S]
        P = {}
        for w in permutations(range(len(S))):
            sign = (-1)**sum(i>j for i,j in combinations(w,2))
            term = {0:1}
            for i,j in enumerate(w):
                term = mult(term,R[i][j])
            P = add(P,term,sign)
        return P
    A = det('1234')
    B = [det(S) for S in combinations('1234',3)]
    F = add(mult(A,A),mult(mult(B[0],B[1]),mult(B[2],B[3])),-1)
    print(' '.join(order), len(A),len(F),min(F.values()),max(F.values()),sum(x<0 for x in F.values()),flush=True)
    return F


if __name__=='__main__':
    convex=list(orders(False))
    inside=list(orders(True))
    check(len(convex)==16 and len(inside)==1,'order enumeration')
    print('convex orders',len(convex),'interior orders',len(inside))
    print('order | support(N4) support(gap) min max negatives')
    for order in convex:
        F=calc(order)
        check(min(F.values())>0,'convex C3 certificate')
    print('Negative control, free interior endpoints')
    check(min(calc(inside[0]).values())<0,'interior order alone')
    print('PASS')

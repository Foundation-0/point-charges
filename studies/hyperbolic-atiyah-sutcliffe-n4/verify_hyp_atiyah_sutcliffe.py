"""Exact Gaussian rationals or enclosing dyadic boxes for the normalized determinant."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import gcd, isqrt, prod
from random import Random

def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


BITS = 384
S = 1 << BITS


class Box:
    """[lo,hi]/S with outward rounding using signed floor divisions."""
    __slots__ = ('lo','hi')

    def __init__(self, lo, hi):
        if hi < lo:
            raise ValueError('empty')
        self.lo, self.hi = lo, hi

    @staticmethod
    def enclose(q):
        t = q.numerator*S
        return Box(t//q.denominator, -((-t)//q.denominator))

    def __add__(self, o):
        return Box(self.lo+o.lo, self.hi+o.hi)

    def __neg__(self):
        return Box(-self.hi, -self.lo)

    def __sub__(self, o):
        return self+(-o)

    def __mul__(self, o):
        a,b,c,d = self.lo,self.hi,o.lo,o.hi
        w = a*c,a*d,b*c,b*d
        return Box(min(w)//S, -((-max(w))//S))

    def __truediv__(self, o):
        check(o.lo>0, 'inseparable pivot or denominator')
        return Box((self.lo*S)//(o.hi if self.lo>=0 else o.lo),
                   -((-self.hi*S)//(o.lo if self.hi>=0 else o.hi)))


def low(x):
    return x.lo if isinstance(x,Box) else x


def high(x):
    return x.hi if isinstance(x,Box) else x


def real_bounds(x):
    return (Q(x.lo,S),Q(x.hi,S)) if isinstance(x,Box) else (x,x)


def sqrtq(q,exact):
    if exact:
        r=Q(isqrt(q.numerator),isqrt(q.denominator))
        check(r*r==q, ('nonsquare',q))
        return r
    a=q.numerator*S*S
    b=q.denominator
    t=isqrt(a//b)
    return Box(t,t+int(t*t*b!=a))


def add(z,w):
    return (z[0]+w[0],z[1]+w[1])


def sub(z,w):
    return (z[0]-w[0],z[1]-w[1])


def mul(z,w):
    x,y=z
    a,b=w
    return (x*a-y*b,x*b+y*a)


def norm(z):
    return z[0]*z[0]+z[1]*z[1]


def div(z,w):
    d=norm(w)
    x,y=mul(z,(w[0],-w[1]))
    return (x/d,y/d)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def endpoints(P,hyp,exact):
    check(len(set(P))==len(P),'duplicate')
    if hyp:
        check(all(dot(x,x)<1 for x in P),'outside')
    cast=Q if exact else Box.enclose
    zero,one=cast(0),cast(1)
    lifts={}
    for i,j in combinations(range(len(P)),2):
        a,b=P[i],P[j]
        v=tuple(y-x for x,y in zip(a,b))
        t=dot(v,v)
        h=dot(a,v) if hyp else 0
        mid=tuple(cast(x-y*h/t if hyp else 0) for x,y in zip(a,v))
        r=sqrtq((h*h+t*(1-dot(a,a)))/(t*t) if hyp else Q(1)/t,exact)
        shift=tuple(cast(y)*r for y in v)
        for I,J,d in [(i,j,shift),(j,i,tuple(-x for x in shift))]:
            x,y,z=(u+w for u,w in zip(mid,d))
            err=x*x+y*y+z*z-one
            check(low(err)<=0<=high(err),'sphere')
            lifts[I,J]=((one+z,zero),(x,y)) if low(z)>=0 else ((x,-y),(one-z,zero))
    return lifts,(one,zero),(zero,zero)


def determinant(data, ids):
    lifts,one,zero=data
    den=one
    mat=[]
    for i in ids:
        row=[one]
        for j in ids:
            if i==j:
                continue
            a,b=lifts[i,j]
            if i<j:
                c,d=lifts[j,i]
                den=mul(den,sub(mul(a,d),mul(b,c)))
            row=[add(mul(a,q),mul(b,p)) for p,q in zip([zero]+row,row+[zero])]
        mat.append(row)
    num=one
    for k in range(len(ids)):
        i=max(range(k,len(ids)),key=lambda i: low(norm(mat[i][k])))
        if i!=k:
            mat[i],mat[k]=mat[k],mat[i]
            num=sub(zero,num)
        pivot=mat[k][k]
        if low(norm(pivot))<=0:
            if isinstance(pivot[0],Box):
                raise ArithmeticError('pivot unresolved')
            return zero
        num=mul(num,pivot)
        for j in range(k+1,len(ids)):
            f=div(mat[j][k],pivot)
            for l in range(k+1,len(ids)):
                mat[j][l]=sub(mat[j][l],mul(f,mat[k][l]))
    check(low(norm(den))>0,'denominator unresolved')
    return div(num,den)


def evaluate(P,hyp=True,exact=False,c3=False):
    pts=[tuple(map(Q,p)) for p in P]
    data=endpoints(pts,hyp,exact)
    ids=list(range(len(P)))
    D=determinant(data,ids)
    sq=norm(D)
    unit=data[1][0]
    margin=sq-unit
    gap=None
    if c3:
        a,b=unit,unit
        for _ in range(len(P)-2):
            a=a*sq
        for i in ids:
            b=b*norm(determinant(data,ids[:i]+ids[i+1:]))
        gap=a-b
    return D,margin,gap


def certify(P,hyp=True,exact=False,c3=False):
    D,m,g=evaluate(P,hyp,exact,c3)
    if low(m)<0 or (c3 and low(g)<0):
        raise ArithmeticError(('violation or uncertainty',P,real_bounds(m),
                               real_bounds(g) if c3 else None))
    return D,m,g


def axis(k):
    # Upper half-plane. Off-axis point (1,1), endpoints u and -v.
    v=[Q(i,3) for i in range(1,k+1)]
    u=[1+1/(1+t) for t in v]
    P=[(0,0,(x*y-1)/(x*y+1)) for x,y in zip(u,v)]+[(Q(2,3),0,Q(1,3))]
    e=[1]
    for y in v:
        e=[a+y*b for a,b in zip(e+[0],[0]+e)]
    ratio=sum(prod(u[:i])*e[k-i] for i in range(k+1))/prod(x+y for x,y in zip(u,v))
    return P,ratio


def charge_test():
    # Barycentric equilibrium, normalized in-plane Hessian.
    sites=[(Q(0),Q(0)),(Q(4),Q(0)),(Q(1),Q(3))]
    counts=[0,0]
    for i in range(1,16):
        for j in range(1,16-i):
            w=[Q(i,16),Q(j,16),Q(16-i-j,16)]
            x=[sum(a*b for a,b in zip(w,col)) for col in zip(*sites)]
            d=[(u-x[0],v-x[1]) for u,v in sites]
            r=[dot(v,v) for v in d]
            a,b,c=(3*sum(t*v[i]*v[j]/z for t,v,z in zip(w,d,r))-int(i==j)
                   for i,j in [(0,0),(0,1),(1,1)])
            def minor(i,j):
                return d[i][0]*d[j][1]-d[i][1]*d[j][0]
            pmin=Q(9,2)*sum(w[i]*w[j]*minor(i,j)**2*r[3-i-j]
                            for i,j in combinations(range(3),2))-prod(r)
            leibniz=sum(w[q]*r[q] for q in range(3))
            check(pmin==18*36*prod(w)*leibniz-prod(r),"area polynomial")
            det=a*c-b*b
            check(a+c==1 and det*prod(r)==2*pmin,'Hessian')
            if a!=0:
                check(det==a*(c-b*b/a),'Schur')
            counts[int(det>0)]+=1
    check(all(counts),'both Hessian signs')
    print('Hessian nonpositive,positive',counts)


def rational():
    # A=2, H=2, U=V=L=3. Upper half-plane pairs (x,x^2+height^2).
    upper=[(Q(0),Q(12)),(Q(-9,46),Q(231,46)),(Q(1,2),Q(13,2)),(Q(0),Q(6))]
    pts=[(2*x/(t+1),0,(t-1)/(t+1)) for x,t in upper]
    actual,_,margin=certify(pts,True,True,True)
    slopes={(3,0):None,(0,3):0,(3,1):-1,(1,3):6,(3,2):3,(2,3):-2,
            (2,0):-12,(0,2):1,(1,0):36,(0,1):Q(-1,3),(2,1):Q(-3,2),(1,2):Q(29,8)}
    z,o=(Q(0),Q(0)),(Q(1),Q(0))
    lines={e:(z,o) if t is None else (o,(Q(t),Q(0))) for e,t in slopes.items()}
    model=determinant((lines,o,z),list(range(4)))
    check(model==actual and margin>0,'interior chart')
    print('interior rational D',actual[0],'squared C3 gap',margin)
    t=Q(1,2**80)
    line=[(0,0,z) for z in (-1+t,-t,t,1-t)]
    for n in (3,4):
        D,m,g=certify(line[:n],True,True,True)
        check(D==(1,0) and m==g==0,'line')
    for k in range(2,25):
        P,F=axis(k)
        D,m,g=certify(P,True,True,k<=3)
        check(D==(F,0) and F>1,'axis formula')
        if k<=3:
            print('rational axis n',k+1,'D',F,'squared C3 gap',g)
        if k==24:
            print('rational axis n 25 D',F)
    triples=[(a,b) for a in range(2,12) for b in range(1,a) if gcd(a,b)==1][:17]
    A=[]
    for a,b in triples:
        x,z=Q(a*a-b*b,a*a+b*b),Q(2*a*b,a*a+b*b)
        A.extend([(x*x-z*z,0,2*x*z),(z*z-x*x,0,-2*x*z)])
    for k in range(1,18):
        D,_,_=certify(A[:2*k],False,True)
        check(D[1]==0 and D[0]>=1,'symmetric circle')
    print('rational noncollinear H n=3..25, rational circle Sp ranks 1..17 PASS')


# Integer coordinates in Tarłowski, AtiyahSutcliffe.lean and AtiyahSutcliffe3D26.lean.
FIVE=list(zip((1198773,212773,-55,-56,-697578),(0,)*5,(-320821,-58745,3,4,117714)))
BASE=[
  (-65,0,0),(-76,0,36),(-105,0,65),(-53,0,247),
  (-23,0,994),(8,0,1537),(-275,-234,1778),(-275,234,1778),
  (37,-23,2189),(37,23,2189),(100,0,3124),(26,-47,3221),
  (26,47,3221),(45,0,3314),(-7,-5,3318),(-7,5,3318),
  (5,-14,3377),(5,14,3377),(-5,0,3390),(0,-5,3412),
  (0,5,3412),(-1,0,3421),(15,0,3423),(0,0,3430),
  (-385,-360,3467),(-385,360,3467)]


def scaled(P,d):
    return [tuple(Q(x,d) for x in p) for p in P]


def bounds(x):
    # Outer enclosure, mantissas in units of 2^-40.
    a,b=real_bounds(x)
    return (a*2**40//1,-((-b*2**40)//1))


def spatial():
    T=[p for p in product((-1,1),repeat=3) if prod(p)==1]
    e=Q(1,2**35)
    near=[(-1+e,0,0),(1-e,0,0),(0,1-e,0),(0,0,1-e)]
    thin=[(Q(-3,4),0,0),(Q(-1,4),e,0),(Q(1,4),0,e),(Q(3,4),e,-e)]
    ref=scaled([(-3,0,0),(3,0,0),(0,0,4)],5)
    for name,P in [('regular',scaled(T,3)),('near-ideal',near),('thin',thin),('reference',ref)]:
        for n in range(3,len(P)+1):
            D,m,g=certify(P[:n],True,False,True)
            check(low(g)>0 and low(m)>0,name)
            print(name,n,'Re,Im',bounds(D[0]),bounds(D[1]),'C3 gap > 2^',low(g).bit_length()-BITS-2)
    for n in (3,4,5):
        P,F=axis(n-1)
        D,_,_=certify(P,True,False,n<=4)
        check(real_bounds(D[0])[0]<=F<=real_bounds(D[0])[1] and low(D[1])<=0<=high(D[1]),'overlap')
    rng=Random(363986)
    for n in range(3,26):
        for _ in range(50 if n<=4 else 1):
            P=scaled([tuple(rng.randrange(-55,56) for _ in range(3)) for _ in range(n)],100)
            certify(P,True,False,n<=4)
    P=[]
    for k in range(1,18):
        x=tuple(rng.randrange(-100,101) for _ in range(3))
        P.extend([x,tuple(-u for u in x)])
        if k==1:
            D,_,_=evaluate(P,False,False)
            check(low(D[0])<=S<=high(D[0]) and low(D[1])<=0<=high(D[1]),"D2 identity")
        else:
            certify(P,False,False)
    print('spatial H n=3,4 x50 each and 5..25 x1, spatial Sp ranks 1..17 PASS')
    P=scaled(FIVE,2**50)
    D,m,g=evaluate(P,True,False,True)
    print('control H5 C3 gap',bounds(g))
    check(high(g)<0 and low(m)>0,'missed C3 falsifier')
    for i in range(5):
        certify(P[:i]+P[i+1:],True,False,True)
    for t in [8,10]:
        P=scaled([(t*x,t*y,z) for x,y,z in BASE],2**40)
        D,_,_=evaluate(P)
        print('control H26 t',t,'Re',bounds(D[0]))
        check((low(D[0])>0 if t==8 else high(D[0])<0) and low(D[1])<=0<=high(D[1]),'H26')
        for i in range(26):
            certify(P[:i]+P[i+1:])
    print('H5 and H26 deletions, 5+52 PASS')


if __name__=='__main__':
    print('dyadic bits',BITS,'printed intervals in units 2^-40')
    charge_test()
    rational()
    spatial()

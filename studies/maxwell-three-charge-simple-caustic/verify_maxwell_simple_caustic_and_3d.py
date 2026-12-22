#!/usr/bin/env python3
"""Exact replay of the simple-caustic proof and the 3D equilibrium counts. Python standard library only. All checks run under -O."""
from fractions import Fraction as Q
from itertools import combinations, product
from math import isqrt, prod
from hashlib import sha256


class Failure(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Failure(tag)


def reject(f, tag):
    try:
        f()
    except Failure as exc:
        check(str(exc) == tag, "unexpected negative control")
    else:
        raise Failure("accepted corruption of " + tag)


class P:
    """Sparse polynomial over Q. A monomial is a sorted string of letters."""
    def __init__(self, data):
        if isinstance(data, str):
            data = {data: 1}
        if not isinstance(data, dict):
            data = {"": data}
        self.c = {m: v for m, v in data.items() if v}

    def __eq__(self, other):
        return self.c == poly(other).c

    def __add__(self, other):
        d = self.c.copy()
        for m, v in poly(other).c.items():
            d[m] = d.get(m, 0) + v
        return P(d)

    __radd__ = __add__

    def __neg__(self):
        return P({m: -v for m, v in self.c.items()})

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        d = {}
        for m, v in self.c.items():
            for n, w in poly(other).c.items():
                k = "".join(sorted(m+n))
                d[k] = d.get(k, 0) + v*w
        return P(d)

    __rmul__ = __mul__

    def __pow__(self, n):
        check(type(n) is int and n >= 0, "power")
        return prod([self]*n, start=P(1))

    def diff(self, x):
        return P({m.replace(x, "", 1): v*m.count(x) for m, v in self.c.items() if x in m})

    def sub(self, **values):
        return sum((v*prod(values.get(i, P(i)) for i in m)
                    for m, v in self.c.items()), P(0))

    def coef(self, x, i):
        return P({m.replace(x, ""): v for m, v in self.c.items() if m.count(x) == i})


def poly(x):
    return x if isinstance(x, P) else P(x)


def variables(names):
    return tuple(map(P, names))


def det2(A):
    return A[0][0]*A[1][1]-A[0][1]*A[1][0]


def det3(A):
    return sum(A[0][i]*(A[1][(i+1)%3]*A[2][(i+2)%3] -
                         A[1][(i+2)%3]*A[2][(i+1)%3]) for i in range(3))


def dot(x, y):
    return sum(a*b for a, b in zip(x, y, strict=True))


def sub(x, y):
    return tuple(a-b for a, b in zip(x, y, strict=True))


def tr(A):
    return sum(A[i][i] for i in range(len(A)))


def mm(A, B):
    return [[dot(row, col) for col in zip(*B)] for row in A]


def shift(S, scale=3, offset=-1):
    return [[scale*x + offset*(i == j) for j, x in enumerate(row)]
            for i, row in enumerate(S)]


def invariants(S):
    return (sum(S[i][i]*S[j][j]-S[i][j]*S[j][i]
                for i, j in combinations(range(3), 2)), det3(S))


def diagram(tamper=0):
    a, b, c, d, e, z = variables("abcdez")
    S = [[a,b,c], [b,d,e], [c,e,1-a-d]]
    E, F = invariants(S)
    H = shift(S)
    D = 27*F - 9*E + 2 + tamper
    check(tr(H) == 0 and det3(H) == D, "3D determinant")
    check(det3(shift(S, z, 1)) == 1+z+E*z**2+F*z**3, "pencil")
    check(det3(shift(H, -1, z)) == z**3+(9*E-3)*z-D, "characteristic")
    T = mm(S, S)
    check(2*E == 1-tr(T) and 6*F == 1-3*tr(T)+2*tr(mm(T,S)), "Newton")
    # Check the diagram in independent formal invariants.
    X, Y, r = variables("xyr")
    Delta = X**2-4*X**3-4*Y+18*X*Y-27*Y**2
    check(-4*(9*X-3)**3-27*(27*Y-9*X+2)**2 == 729*Delta, "discriminant")
    check(27*Delta == 4*(1-3*X)**3-(27*Y-9*X+2)**2, "bounds")
    for j in (-1, 1):
        A = (1-j*r)*Q(1,3)
        B = (1+2*j*r)*Q(1,3)
        check(3*(A*A+2*A*B) == 1-r*r and
              27*A*A*B == 1-3*r*r+2*j*r**3, "double eigenvalue")
    check(3*((Q(1,3)+r)*(Q(1,3)-r)+Q(2,9)) == 1-3*r*r, "wall")
    # General polynomial Gram identities for five arbitrary vectors, no normalization.
    U = [variables(k) for k in ("abc","def","ghi","jkl","mno")]
    W = variables("pqrst")
    frame(U, W)


def frame(U, W):
    S = [[sum(w*v[i]*v[j] for v,w in zip(U,W,strict=True))
          for j in range(3)] for i in range(3)]
    E, F = invariants(S)
    pairs = sum(W[i]*W[j]*(dot(U[i],U[i])*dot(U[j],U[j])-dot(U[i],U[j])**2)
                for i,j in combinations(range(len(U)), 2))
    triples = sum(prod(W[i] for i in J)*det3([U[i] for i in J])**2
                  for J in combinations(range(len(U)), 3))
    check((E,F) == (pairs, triples), "Gram")
    return S


def planar():
    # Sites (0,0), (1,0), (u,v), arbitrary barycentrics.
    a,b,u,v = variables("abuv")
    w = [a,b,1-a-b]
    pts = [(0,0),(1,0),(u,v)]
    x = [sum(m*p[i] for m,p in zip(w,pts)) for i in range(2)]
    V = [sub(p,x) for p in pts]
    R = [dot(p,p) for p in V]
    J = dot(w,R)
    check(J == a*b+w[2]*(a*(u*u+v*v)+b*((u-1)**2+v*v)), "power")
    pair = 0
    for i in range(3):
        j,k = (i+1)%3,(i+2)%3
        check(det2([V[j],V[k]]) == v*w[i], "planar area")
        pair += w[j]*w[k]*R[i]*det2([V[j],V[k]])**2
    check(pair == v*v*prod(w)*J, "planar determinant")
    for d in (2,3):
        for n in range(d+1,6):
            for j in range(1,13):
                sites = [tuple(Q((i+2)**k) for k in range(1,d+1)) for i in range(n)]
                W = [Q((i*j+1)%13+1) for i in range(n)]
                W = [m/sum(W) for m in W]
                pos = [dot(W,col) for col in zip(*sites)]
                V = [sub(p,pos) for p in sites]
                R = [dot(p,p) for p in V]
                weights = [m/r for m,r in zip(W,R)]
                if d == 3:
                    S = frame(V,weights)
                    E,F = invariants(S)
                    check(tr(S) == 1 and det3(shift(S)) == 27*F-9*E+2, "Q Gram")
                elif n == 3:
                    S = [[sum(m*p[i]*p[k] for m,p in zip(weights,V))
                          for k in range(2)] for i in range(2)]
                    B = [sub(p,sites[2]) for p in sites[:2]]
                    D = det2(B)
                    L = [[(i == k)/W[i]+1/W[2]-3*dot(B[k],sub(
                        [a/R[i] for a in V[i]], [a/R[2] for a in V[2]]))
                          for k in range(2)] for i in range(2)]
                    check(det2(S)*prod(R) == D**2*prod(W)*dot(W,R)
                          and det2(L)*prod(W) == 9*det2(S)-2 == det2(shift(S)),
                          "Q planar log Jacobian")


def supplementary():
    # Planar complex interpolation. Capital letters are formal conjugates.
    z,Z,b,B,c,C,w,W = variables("zZbBcCwW")
    lhs = (b-w)*Z+z*(2*C+Z*(W+B))
    check(lhs-(2*z*C+z*Z*B-c*Z**2) == Z*(z*W+b+c*Z-w), "phase")
    # Incenter and Heron in semiperimeter defects.
    a,b,c = variables("abc")
    L = a+b+c
    H = L*(L-2*a)*(L-2*b)*(L-2*c)
    check(H == 4*b*b*c*c-(b*b+c*c-a*a)**2 and
          b*c*c+c*b*b-a*b*c == b*c*(L-2*a), "incenter")
    h,y = variables("hy")
    n = 2*y*(h-y)**2
    check(n.diff("y")*(1+y*y)-3*y*n == 2*(h-y)*(h-3*y-2*h*y*y),
          "fold derivative")
    # Regular simplex Gram matrix in R^4 and the general four-site formula.
    for i in range(1,15):
        weights = [Q(1),Q(i),Q(17-i),Q(i*i)]
        M = [w/sum(weights) for w in weights]
        V = [[(k == j)-M[j] for j in range(4)] for k in range(4)]
        R = [dot(v,v) for v in V]
        check(R == [1+dot(M,M)-2*m for m in M], "simplex R")
        total = Q(0)
        for k in range(4):
            ids = [j for j in range(4) if j != k]
            G = [[dot(V[i],V[j]) for j in ids] for i in ids]
            check(det3(G) == 4*M[k]**2,"simplex volume")
            total += det3(G)*prod(M[j]/R[j] for j in ids)
        check(total*prod(R) == 4*prod(M)*dot(M,R), "four-site e3")
    # Polar charge law and isotropic center degeneracy.
    t = P("t")
    W = 3+2*t
    a,b = P(Q(3,2)),2*t
    e,f = a*a+2*a*b,a*a*b
    check(27*f-9*W*e+2*W**3 == -2*(a-b)**3, "polar center")
    check(Q(3,4)-Q(5,32)*Q(1,32) == Q(3,4)-Q(5,1024), "ABK law")


def coarse(N):
    points = set()
    for i in range(1,N):
        for j in range(1,N-i):
            k = N-i-j
            X,Y = 100*j+22*k, 6*k
            a = X*X+Y*Y
            b = (X-100*N)**2+Y*Y
            c = (X-22*N)**2+(Y-6*N)**2
            if 9*600**2*i*j*k*(i*a+j*b+k*c) > 2*a*b*c:
                points.add((i,j))
    sizes = []
    while points:
        queue = [points.pop()]
        for i,j in queue:
            for p in ((i+1,j),(i-1,j),(i,j+1),(i,j-1),(i+1,j-1),(i-1,j+1)):
                if p in points:
                    points.remove(p)
                    queue.append(p)
        sizes.append(len(queue))
    return sorted(sizes)


def local_algebra(tamper=0):
    a,b,c,d,h,k,s,t = variables("abcdhkst")
    # Table for 1,h,k,h^2,hk,k^2,... by total degree then k exponent.
    M = [1,0,0,1,0,2,a,b,c,d,1+a*a+b*b*Q(1,2),a*b+b*c*Q(1,2),
         b*b+c*c*Q(1,2),b*c+c*d*Q(1,2),4+c*c+d*d*Q(1,2)]

    def expect(f):
        out = P(0)
        for m,v in f.c.items():
            i,j = m.count("h"),m.count("k")
            out += v*P(m.replace("h","").replace("k",""))*M[(i+j)*(i+j+1)//2+j]
        return out

    relation = 4+2*a*c+b*d-2*b*b-c*c
    check(2*(2+a*c+b*d*Q(1,2)-M[12]) == relation, "row relation")
    R = h*h+k*k
    m = h*s+k*t
    L = 3*h*s+Q(3,2)*k*t
    l = L-expect(R*L)*Q(1,3)
    A,G = 2*a-3*c,3*b-d*Q(1,2)
    U = 2*h*h*m-2*s*h*R
    H11 = expect(U+h*h*l)
    H12 = expect(2*h*k*m-R*(s*k+t*h)+h*k*l)
    check(H11 == A*s+G*t and H12 == (4*b-d)*s+(Q(5,2)*c-a)*t, "first jets")
    second = expect(h*h*(4*m*m-(s*s+t*t)*R)-4*s*h*R*m+s*s*R*R+U*l)-H12**2
    # tangent (s,t)=(G,-A). Eliminate a,d without division by b or c.
    change = dict(d=6*b-2*s, a=(3*c-t)*Q(1,2))
    norm = s*s+t*t*Q(1,2)
    red = relation.sub(**change)
    check(red == 4+4*(b-s*Q(1,4))**2+2*(c-t*Q(1,4))**2-norm*Q(1,4),
          "disk")
    z = -second.sub(**change)+(s*s-t*t*Q(1,4))*red
    X = b*b-c*c*Q(1,2)
    Y = t*t*Q(1,2)-s*s
    check(z == 2*norm**2+X*Y+2*b*c*s*t+(b*s-c*t*Q(1,2))*(2*s*s+t*t*Q(1,2)),
          "physical curvature")
    check(X**2+2*b*b*c*c == (b*b+c*c*Q(1,2))**2 and Y**2+2*s*s*t*t == norm**2,
          "curvature bound")
    third = expect(15*h**3-9*h*R)*Q(1,3)
    mixed = expect(15*h*h*k-3*k*R)*Q(1,3)
    fourth = expect(105*h**4-90*h*h*R+9*R**2)*Q(1,3)
    check(third == A and mixed == 4*b-d, "fixed cubic")
    cusp = dict(a=Q(3,2)*c)
    check((fourth-3*mixed**2-24*relation).sub(**cusp)
          == -76-20*b*b-39*c*c-Q(3,2)*d*d, "quartic")
    # Pair derivative of projective conormal with q_i k_i.
    proj = -H12+expect(-s*R*k+3*h*k*m)*Q(1,2)
    check(proj == -G*s-(c-a)*t, "dual")
    for log in (0,1):
        B = c-a+log*Q(3,4)*c
        check(proj-log*Q(3,4)*c*t == -G*s-B*t, "log dual")
        I = 4*(G*G-A*B)+tamper
        check(I+4*relation == 16+28*b*b-8*b*d+d*d+8*a*a-
              (12+6*log)*a*c+(8+9*log)*c*c, "turn")
        check(8*(8+9*log) > (6+3*log)**2 and 28 > 16, "turn positive")


def tetra(tamper=0):
    x,y,w = variables("xyw")
    # q_axis^2 and normalized transverse curvature.
    a, b = 72*w*w*(1-w)**4, (1+2*w*w)**3
    check(a.diff("w")*b-a*b.diff("w") ==
          144*w*(1-w)**3*(1+2*w*w)**2*(1+w)*(1-4*w+tamper), "axis derivative")
    check(a.sub(w=Q(1,4)) == b.sub(w=Q(1,4)) and
          3*(1-w)-2*(1+2*w*w) == (1+w)*(1-4*w), "axis threshold")
    N = x**3+2
    R = x**6+2*x**3+3
    l = x*x*(x*x+x+1)
    T = N+y
    F = (x+1)*y*y+(1+x-x*x)*y+1+x-2*x*x-x**3-x**4-x**5
    check(F == (x+1)*(T**2+x**6+2+y*y-2*T)*Q(1,2)-l*T, "base ratios")
    check(T**2+x**6+2+y*y-2*y*T == 2*R and
          (x*x-1)*l == x*x*(x**3-1)*(x+1), "apex ratio")
    # Log derivative of q^2 on F=0, multiplied by x y (x+1)(x²+x+1) T R F_y.
    K = x*x+x+1
    dx = 3*y*(x*(x+1)*K*T*R.diff("x")+x*K*T*R-2*(x+1)*K*T*R
              -x*(x+1)*K.diff("x")*T*R-x*(x+1)*K*T.diff("x")*R)
    dy = x*(x+1)*K*R*(2*T-3*y)
    G = dx*F.diff("y")-dy*F.diff("x")
    B = sum(n*x**j for j,n in enumerate([9,45,114,189,210,175,119,60,20,4]))
    C = (x**7+x**6+x**5+5*x**4+5*x**3+2*x**2+3*x+3
         +y*(2*x**4+2*x**3+x**2+3*x+3))
    # Pseudo-remainder using (x+1)y² = -(1+x-x²)y - F(x,0).
    r = (x+1)*G-2*(x-1)**2*B*C
    for j in (3,2):
        r = (x+1)*r-r.coef("y",j)*y**(j-2)*F
    check(r == 0, "off-axis monotonicity")
    check(F.sub(x=1,y=1) == 0 and B.sub(x=1)*C.sub(x=1,y=1) ==
          42*2*3*4*6*5, "cubic crossing")
    # regular tetrahedral unit frame, no square roots in rank-one projectors
    U = [(1,1,1),(1,-1,-1),(-1,1,-1),(-1,-1,1)]
    check(shift(frame(U,[Q(1,12)]*4)) == [[0]*3 for _ in U[:3]], "isotropic")


class I:
    """Closed rational intervals. Endpoints are never binary floats."""
    def __init__(self, a, b=None):
        b = a if b is None else b
        check(isinstance(a,(int,Q)) and isinstance(b,(int,Q)) and a <= b, "interval")
        self.lo, self.hi = Q(a), Q(b)

    def __add__(self, other):
        t = iv(other)
        return I(self.lo+t.lo,self.hi+t.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi,-self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        if isinstance(other, (int,Q)):
            a,b = self.lo*other,self.hi*other
            return I(min(a,b),max(a,b))
        T = (self.lo*other.lo,self.lo*other.hi,self.hi*other.lo,self.hi*other.hi)
        return I(min(T),max(T))

    __rmul__ = __mul__

    def __truediv__(self, other):
        t = iv(other)
        check(t.lo*t.hi > 0, "interval pole")
        return self*I(1/t.hi,1/t.lo)

    def __rtruediv__(self, other):
        return iv(other)/self

    def __pow__(self, n):
        check(type(n) is int and n >= 0, "interval power")
        return prod([self]*n, start=I(1))

    def mid(self):
        return (self.lo+self.hi)/2

    def mag(self):
        return max(abs(self.lo),abs(self.hi))

    def sqrt(self):
        check(self.lo >= 0, "sqrt sign")
        D = 10**55
        l = isqrt(self.lo.numerator*D*D//self.lo.denominator)
        r = isqrt(self.hi.numerator*D*D//self.hi.denominator)+1
        check(Q(l*l,D*D) <= self.lo <= self.hi < Q(r*r,D*D), "sqrt")
        return I(Q(l,D),Q(r,D))


def iv(x):
    return x if isinstance(x,I) else I(x)


def box(point, radius):
    return [I(c-radius,c+radius) for c in point]


def solve(A, f):
    d = det2(A)
    check(d != 0, "inverse")
    return [(f[0]*A[1][1]-f[1]*A[0][1])/d,
            (f[1]*A[0][0]-f[0]*A[1][0])/d]


def inclusion(f, J, radius, tag):
    # x -> x - Y f(x) strictly contracts the closed infinity ball.
    A = [[e.mid() for e in row] for row in J]
    step = solve(A,f)
    cols = [solve(A,list(col)) for col in zip(*J)]
    for i in range(2):
        norm = sum(((i == j)-cols[j][i]).mag() for j in range(2))
        check(step[i].mag()+radius*norm < radius*Q(1,2), tag)


def iso_polys(flat):
    z,v,l = variables("zvl")
    m = 1-v if flat else 1-l*v
    p = l if flat else P(1)
    r = P(1) if flat else l
    s = p*z
    R = 1+s+p*v*v
    W = R**2-4*s
    L = m*m+r*r*z
    B = p*v*v*(m*R+2*s)*L+(1-m)*m*m*W
    C = p*v*(m*(R-2)-R+2*s)*L-(1-m)*m*r*W
    D = W*L
    J = m*(1+l*v)-s if flat else m*(l+v)-l*s
    E = 9*(m*m-s)*v*J-2*D
    check(9*(B*(D-B)-z*C*C) == D*(E+2*D), "iso determinant")
    G = (2*D-3*B)*E.diff("v")-6*z*C*E.diff("z")
    # Axis Hxx=0, Hyy=0. Check factorization including signs.
    X = 3*m-(1+p*v*v)
    Y = 2*(1+p*v*v)-3*m
    check((2*D-3*B).sub(z=0) == X*(1+p*v*v)*m*m and
          (3*B-D).sub(z=0) == Y*(1+p*v*v)*m*m and X == -2*Y.sub(v=v*Q(1,2)),
          "axis factors")
    check(E.sub(l=0) == ((1-v)**2*(9*v*(1-v)-2)-2*z if flat else
          -2*z*z-13*z*v*v+4*z-2*v**4+5*v*v-2), "shape limit")
    z0,v2 = (Q(49,1536),Q(25,144)) if flat else (Q(13,153),Q(98,153))
    for f in (E,G):
        g = f.sub(l=0,z=z0)
        if flat:
            check(g.sub(v=Q(5,12)) == 0, "flat contact")
        else:
            check(all(m.count("v") % 2 == int(f == G) for m in g.c)
                  and sum(n*v2**(len(m)//2) for m,n in g.c.items()) == 0, "tall contact")
    return [encode(f) for f in (E,G,E.diff("z"),E.diff("v"),G.diff("z"),G.diff("v"))]


def encode(f):
    return [(m.count("z"),m.count("v"),m.count("l"),n) for m,n in f.c.items()]


def eval_iso(polys, z, v, l):
    # All three variables are positive or nonnegative. Evaluate a common
    # denominator per variable at each endpoint and sum by coefficient sign.
    def powers(t):
        return [t.numerator**i*t.denominator**(12-i) for i in range(13)]
    def tab(ts):
        return [powers(t) for t in ts], prod(t.denominator**12 for t in ts)
    interval = isinstance(z,I)
    if interval:
        check(min(z.lo,v.lo,l.lo) >= 0, "positive chart")
        (a,b,c),D = tab((z.lo,v.lo,l.lo))
        (u,w,h),K = tab((z.hi,v.hi,l.hi))
    else:
        (a,b,c),D = tab((z,v,l))
    out = []
    for terms in polys:
        if interval:
            low = high = low_neg = high_neg = 0
            for i,j,k,n in terms:
                if n >= 0:
                    low += n*a[i]*b[j]*c[k]
                    high += n*u[i]*w[j]*h[k]
                else:
                    low_neg += n*u[i]*w[j]*h[k]
                    high_neg += n*a[i]*b[j]*c[k]
            out.append(I(Q(low,D)+Q(low_neg,K), Q(high,K)+Q(high_neg,D)))
        else:
            out.append(Q(sum(n*a[i]*b[j]*c[k] for i,j,k,n in terms),D))
    return out[:2],[out[2:4],out[4:]]


def certify_iso(flat, polys, l, guess, rad=Q(1,10**14), corrupt=False):
    p,r = (l,I(1)) if flat else (I(1),l)
    # Positive pitch root of p v²+3 r v - 2 = 0.
    pitch = 4/(3*r+(9*r*r+8*p).sqrt())
    def X(v):
        return 2-3*r*v-p*v*v
    check(X(pitch.lo).hi >= 0 and X(pitch.hi).lo <= 0
          and pitch.lo > pitch.hi/2 and (1-r*pitch).lo > 0, "pitch")
    if l.lo == l.hi:
        check(X(pitch.lo).lo > 0 and X(pitch.hi).hi <= 0, "axis isolation")
    mid = (pitch.lo+pitch.hi)*Q(3,8)
    check(X(mid).lo > 0 and X(2*mid).hi < 0, "interior")
    point = guess
    scale = 1 << 104
    for _ in range(16):
        f,J = eval_iso(polys,*point,l.mid())
        step = solve(J,f)
        point = [Q(round((x-d)*scale),scale) for x,d in zip(point,step)]
        if max(map(abs, step)) < rad/128:
            break
    if corrupt:
        point[0] += 10*rad
    z,v = box(point,rad)
    check(z.lo > 0 and v.lo > 0 and (1-r*v).lo > 0 and
          ((1-r*v)**2-p*z).lo > 0, "contact interior")
    residual,_ = eval_iso(polys,*map(I,point),l)
    _,jac = eval_iso(polys,z,v,l)
    inclusion(residual,jac,rad,"contact box")
    return point, (pitch,z.sqrt(),v)


def grid():
    digest = sha256()
    count = 0
    for flat in (True,False):
        polys = iso_polys(flat)
        prev = ([Q(49,1536),Q(5,12)] if flat else [Q(13,153),Q(4,5)])
        tail = certify_iso(flat,polys,I(0,Q(1,10**13)),prev,Q(1,10**8))[1]
        reject(lambda: certify_iso(flat,polys,I(0),prev,corrupt=True),"contact box")
        print("flat" if flat else "tall", "tail pitch, |u|, v", display(tail,6))
        for i in [Q(1,10**24),Q(1,10**8)]+[Q(j,128) for j in range(1,129)]:
            l = i*i if flat else i
            prev, root = certify_iso(flat,polys,I(l),prev)
            if flat or i != 1:
                count += 1
                digest.update(str((flat,l,[(x.lo,x.hi) for x in root])).encode())
        if flat:
            for l in (Q(3,2),Q(2),Q(5,2),Q(3)):
                prev, root = certify_iso(True,polys,I(l),prev)
            print("equilateral pitch, |u|, v", display(root,8))
    check(count == 259, "grid size")
    print("259 rational heights + sqrt(3), grid boxes sha256",digest.hexdigest())


def display(items, places):
    D = 10**places
    return " ".join("["+str(x.lo*D//1)+","+str(-((-x.hi*D)//1))+"]" for x in items)


# In the mirror y=0 the two nonreal equatorial sites have identical radii.
# This removes sqrt(3) exactly. Each decimal seed is an exact rational.
ABK = [
    ("0","0",1),
    ("0",".0099782484719764074678",2),
    ("-.1941024118603658812366","0",3),
    ("-.1199021692851868046737","0",3),
    ("-.0017772150149467940681","0",3),
    (".0055082032907868189745",".0120631230461498839772",6),
    (".0093343815272325723941",".0152433500561318670592",6)]
RATIONAL = [
    ("0","0",1),
    ("0",".0076101856707492900029",2),
    ("-.1931411983592291548619","0",3),
    ("-.1216564917429258729153","0",3),
    ("-.0010242686667171672154","0",3),
    (".0024104429881012755023",".0081650594509133966949",6),
    (".0124094799787935685350",".0171384489525826671561",6)]
EQUAL = [
    ("0","0",1),
    ("0",".1300466464672577744302",2),
    ("-.0137005370390881370835","0",3),
    (".0324867182124888773364",".1361727463647049700494",6),
    (".1828477042167394899414",".2727484754217510222405",6)]


def field(h,q,x,z):
    f,g,W,U,B,C,T = [I(0)]*7
    for X,Z,Y,m in [(1-x,-z,0,1),(-Q(1,2)-x,-z,Q(3,4),2),
                    (-x,h-z,0,q),(-x,-h-z,0,q)]:
        R = X*X+Z*Z+Y
        w = m/(R*R.sqrt())
        f,g,W = f+w*X,g+w*Z,W+w
        U,B,C,T = U+w*X*X/R,B+w*X*Z/R,C+w*Z*Z/R,T+w*Y/R
    J = [[3*U-W,3*B],[3*B,3*C-W]]
    S = [[U/W,I(0),B/W],[I(0),T/W,I(0)],[B/W,I(0),C/W]]
    return [f,g],J,S


def atlas(h,q,seeds,name,verbose=True):
    radius = Q(1,10**16)
    centers = []
    counts = [0,0,0]
    if verbose:
        print(name, "size index (10^12 e2, 10^12 e3, 10^12 det)")
    for X,Z,size in seeds:
        p = (Q(X),Q(Z))
        x,z = box(p,radius)
        f,_,_ = field(h,q,*map(I,p))
        _,J,S = field(h,q,x,z)
        inclusion(f,J,radius,"five box")
        check(all(t == 0 or abs(t)>radius for t in p) and p[1]>=0 and
              size == (3 if p[0] else 1)*(2 if p[1] else 1), "orbit")
        for a,b in centers:
            check(max(abs(a-p[0]),abs(b-p[1])) > 2*radius,"disjoint")
        centers.append(p)
        E,F = invariants(S)
        D = det3(shift(S))
        check(D.lo*D.hi>0 and tr(S).lo<=1<=tr(S).hi, "Morse")
        D2 = 27*F-9*E+2
        check(D.lo <= D2.hi and D2.lo <= D.hi and
              max(t.hi-t.lo for t in (E,F,D)) < Q(1,10**12), "moments")
        index = 1 if D.hi < 0 else 2
        counts[index] += size
        if verbose:
            print(size,index,display((E,F,D),12))
    if verbose:
        print("exhausted mirror, leaves by test",cover(h,q,centers))
    check(counts[2]-counts[1] == 4 and sum(counts) == (18 if name == "equal" else 24),
          "five totals")



# Global search in a symmetry mirror. Integers denote units of 1/SCALE.
SCALE = 1 << 78


class Grid:
    __slots__ = ("a","b")

    def __init__(self, a, b):
        self.a, self.b = a,b

    def __add__(self,t):
        return Grid(self.a+t.a,self.b+t.b)

    def __sub__(self,t):
        return Grid(self.a-t.b,self.b-t.a)

    def __neg__(self):
        return Grid(-self.b,-self.a)

    def __mul__(self,t):
        if isinstance(t,int):
            check(t >= 0, "grid sign")
            return Grid(t*self.a,t*self.b)
        aa,ab,ba,bb = self.a*t.a,self.a*t.b,self.b*t.a,self.b*t.b
        return Grid(min(aa,ab,ba,bb)//SCALE,-(-max(aa,ab,ba,bb)//SCALE))

    def sq(self):
        lo = 0 if self.a <= 0 <= self.b else min(self.a*self.a,self.b*self.b)
        return Grid(lo//SCALE,-(-max(self.a*self.a,self.b*self.b)//SCALE))

    def signed(self):
        return self.a > 0 or self.b < 0

    def mid(self):
        v = (self.a+self.b)//2
        return Grid(v,v)

    def width(self):
        return self.b-self.a


def fixed(x):
    r = iv(x)
    return Grid(r.lo*SCALE//1,-((-r.hi*SCALE)//1))


def inverse_power(R,p):
    # floor(SCALE / (n/SCALE)^(p/2)), with 1 ulp added at the upper end.
    return Grid(isqrt(SCALE**(2+p)//R.b**p),isqrt(SCALE**(2+p)//R.a**p)+1)


def cover(h,q,centers):
    # Verify uniqueness on enlarged neighborhoods before using them as leaves.
    width = Q(1,10**8)
    for p in centers:
        f,_,_ = field(h,q,*map(I,p))
        _,J,_ = field(h,q,*box(p,width))
        inclusion(f,J,width,"large box")
    check(h.lo > Q(1,6) and Q(1,256) < iv(q).lo <= iv(q).hi <= 1 and
          Q(128**2,256) > 4/(Q(1,3)-Q(1,128))**2, "pole dominance")
    H,Qp = fixed(h),fixed(q)
    one,two,half,yy,zero = [fixed(x) for x in (1,2,Q(1,2),Q(3,4),0)]
    boxes = [(a*SCALE//1,b*SCALE//1) for a,b in centers]
    eps = width*SCALE//1-1
    stack = [(Grid(-SCALE//2,SCALE), Grid(0,H.b),0)]
    counts = [0,0,0,0]
    while stack:
        x,z,depth = stack.pop()
        check(depth < 112, "cover depth")
        if x.width() <= 2*eps and z.width() <= 2*eps and any(
            a-eps <= x.a and x.b <= a+eps and b-eps <= z.a and z.b <= b+eps
            for a,b in boxes):
            counts[0] += 1
            continue
        terms = [(one-x,-z,zero,one),(-half-x,-z,yy,two),
                 (-x,H-z,zero,Qp),(-x,-H-z,zero,Qp)]
        rs = [a.sq()+b.sq()+c for a,b,c,_ in terms]
        if any(R.b <= SCALE//128**2 for R in rs):
            counts[1] += 1
            continue
        if all(R.a > 0 for R in rs):
            U = V = A = B = C = zero
            for (a,b,_,m),R in zip(terms,rs):
                f = m*inverse_power(R,3)
                g = m*inverse_power(R,5)*3
                U,V = U+a*f,V+b*f
                A,B,C = A+a.sq()*g-f,B+a*b*g,C+b.sq()*g-f
            if U.signed() or V.signed():
                counts[2] += 1
                continue
            dx,dz = x-x.mid(),z-z.mid()
            U,V = A*dx+B*dz,B*dx+C*dz
            for a,b,c,m in terms:
                # Displacements at the midpoint still enclose the true height.
                a,b = Grid(a.a+dx.b,a.b+dx.a),Grid(b.a+dz.b,b.b+dz.a)
                R = a.sq()+b.sq()+c
                check(R.a > 0, "midpoint distance")
                f = m*inverse_power(R,3)
                U,V = U+a*f,V+b*f
            if U.signed() or V.signed():
                counts[3] += 1
                continue
        along_x = x.width() >= z.width()
        r = x if along_x else z
        mid = r.mid().a
        for t in (Grid(r.a,mid),Grid(mid,r.b)):
            stack.append((t,z,depth+1) if along_x else (x,t,depth+1))
    return counts


def five():
    h = I(Q(1,32)).sqrt()
    q = (Q(3,4)-Q(5,1024))*h**3
    atlas(h,q,ABK,"ABK")
    atlas(h,Q(541,131072),RATIONAL,"rational")
    atlas(I(Q(28,25)),I(1),EQUAL,"equal")
    reject(lambda: atlas(h,q,RATIONAL,"wrong",False),"five box")
    reject(lambda: atlas(h,q,ABK[:2]+ABK[1:],"bad",False),"disjoint")


def turn_intervals():
    # Four times G²-A B after using the frame relation. Enclose the
    # homogeneous part on max(|x|,|y|)=1 by interval subdivision.
    for cross, diag in [(12,8),(18,17),(8,1)]:
        lead = 28 if diag == 1 else 8
        for j in range(-128,128):
            r = I(Q(j,128), Q(j+1,128))
            for x,y in [(I(1),r),(r,I(1))]:
                v = lead*x*x-cross*x*y+diag*y*y
                check(v.lo > Q(1,4) and v.hi < 44, "turn interval")


def main():
    planar()
    supplementary()
    check((coarse(90),coarse(360)) == ([2,43],[712]),"lattice")
    print("planar and coarse/fine 90: [2,43] 360: [712]")
    local_algebra()
    turn_intervals()
    diagram()
    tetra()
    print("frame, curvature, quartic, turn, Gram, diagram, tetrahedron OK")
    grid()
    five()
    reject(lambda: diagram(1),"3D determinant")
    reject(lambda: local_algebra(1),"turn")
    reject(lambda: tetra(1),"axis derivative")
    reject(lambda: 1/I(-1,1),"interval pole")
    print("8 tamper / negative controls rejected. PASS")


if __name__ == "__main__":
    main()

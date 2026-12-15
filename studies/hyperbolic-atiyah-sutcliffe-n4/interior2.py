"""Construct four factors of the polynomial certificate for a point inside a triangle.

Standard output is the input to interior_product.cpp. Print receipts to stderr.
Packed base-64 exponents represent (A-1,H-1,U-1,V-1,L-1,X,Y).
"""
from itertools import combinations, permutations
import sys


def check(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def degrees(p):
    return [max((k//64**i) % 64 for k in p) for i in range(7)] if p else [0]*7


def add(a, b, sign=1):
    r = dict(a)
    for x, u in b.items():
        r[x] = r.get(x, 0)+sign*u
    return {k: v for k, v in r.items() if v}


def sub(a, b):
    return add(a, b, -1)


def neg(a):
    return {k: -v for k, v in a.items()}


def mul(a, b):
    check(all(i+j < 64 for i, j in zip(degrees(a), degrees(b))), 'exponent carry')
    r = {}
    for x, u in a.items():
        for y, v in b.items():
            r[x+y] = r.get(x+y, 0)+u*v
    return {k: v for k, v in r.items() if v}


def prod(*factors):
    r = one
    for x in factors:
        r = mul(r, x)
    return r


one = {0: 1}
A, H, U, V, L = [add(one, {64**i: 1}) for i in range(5)]
X, Y = {64**5: 1}, {64**6: 1}
B = mul(A, L)
spin = {'41': ({}, one), '14': (one, {}), '42': (one, neg(one)), '24': (one, B),
        '34': (one, neg(A)), '43': (one, L), '31': (one, neg(prod(H, A, U))),
        '21': (one, prod(H, V, B)), '12': (V, neg(one)), '13': (U, L),
        '32': (one, neg(X)), '23': (one, Y)}


def row(i, vertices):
    p = [one]
    for j in vertices:
        if i != j:
            x, y = spin[i+j]
            p = [add(mul(b, x), mul(a, y)) for a, b in zip([{}]+p, p+[{}])]
    return p


def det(vertices):
    rows = [row(i, vertices) for i in vertices]
    p = {}
    for w in permutations(range(len(vertices))):
        sign = (-1)**sum(i > j for i, j in combinations(w, 2))
        term = prod(*(rows[i][j] for i, j in enumerate(w)))
        p = add(p, term, sign)
    return p


def emit(p):
    check(degrees(p)[5:] == [0, 0], 'unreduced')
    print(len(p))
    for x, y in sorted(p.items()):
        print(*[(x//64**i) % 64 for i in range(5)], y)


def main():
    f = det('1234')
    g = [det(s) for s in combinations('1234', 3)]
    gap = sub(mul(f, f), mul(mul(g[0], g[1]), mul(g[2], g[3])))
    check(degrees(gap)[5:] == [2, 2], 'bidegree')
    coeff = [[{} for _ in range(3)] for _ in range(3)]
    for x, v in gap.items():
        coeff[(x//64**5) % 64][x//64**6][x % 64**5] = v

    # Geodesic concurrence forces X-Y = D/W and XY = Z/W.
    P = mul(U, sub(sub(prod(H, B, V, V), one), mul(sub(B, one), V)))
    R = mul(V, sub(sub(prod(H, A, U, U), L), mul(sub(A, L), U)))
    W = add(P, R)
    K = mul(sub(A, one), add(L, one))
    D = sub(mul(K, P), mul(sub(B, one), W))
    Z = mul(B, sub(W, prod(U, V, sub(H, one), K)))
    check(min(W.values()) > 0 and min(Z.values()) > 0, 'concurrence')
    T, WZ, WD = mul(W, W), mul(W, Z), mul(W, D)
    # For each X^i Y^j give the constant and linear parts after multiplying by W^2.
    rules = [(0, 0, T, {}), (1, 0, WD, T), (0, 1, {}, T), (1, 1, WZ, {}),
             (2, 0, add(mul(D, D), WZ), WD), (0, 2, WZ, neg(WD)),
             (2, 1, mul(Z, D), WZ), (1, 2, {}, WZ), (2, 2, mul(Z, Z), {})]
    h0, h1 = {}, {}
    for i, j, a, t in rules:
        h0 = add(h0, mul(a, coeff[i][j]))
        h1 = add(h1, mul(t, coeff[i][j]))
    check(min(h1.values()) > 0, 'slope')
    print('gap terms', len(gap), 'slope terms', len(h1), 'minimum', min(h1.values()),
          'degrees', degrees(h1)[:5], file=sys.stderr)
    for p in (h1, add(mul(Z, h1), mul(D, h0)), neg(h0), mul(W, h0)):
        emit(p)


if __name__ == '__main__':
    main()

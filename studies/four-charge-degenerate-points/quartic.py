"""Local model at an order-4 point: p(y) = F4(y) + c3(y) + c2(y) + c1(y), all terms harmonic.
Harmonic homogeneous polynomials are represented by symmetric tensors; here we just work with Taylor
coefficients of the potential computed from the charges, plus free lower-order harmonic terms."""
import numpy as np, itertools, json, sys

def taylor_grad(a, q, order):
    """Returns a function G(y) = gradient of the Taylor polynomial of V at 0 of the given homogeneous degree,
    evaluated by direct tensor contraction. Implemented through derivative tensors of 1/r."""
    r = np.linalg.norm(a, axis=1); u = a/r[:, None]
    # V_l(y) = sum_i q_i / r_i^(l+1) * |y|^l P_l(u_i . y/|y|)
    import numpy.polynomial.legendre as L
    coef = np.zeros(order+1); coef[order] = 1; mono = L.leg2poly(coef)          # P_l(t) = sum_k mono[k] t^k
    w = q/r**(order+1)
    def V(y):
        y = np.atleast_2d(y); n2 = (y*y).sum(1); t = y @ u.T                      # m, n
        out = np.zeros(len(y))
        for k in range(order, -1, -2):
            if mono[k] != 0: out += mono[k]*((t**k) @ w)*n2**((order-k)//2)
        return out
    def G(y):
        y = np.atleast_2d(y); n2 = (y*y).sum(1); t = y @ u.T
        out = np.zeros_like(y)
        for k in range(order, -1, -2):
            if mono[k] == 0: continue
            e = (order-k)//2
            if k > 0: out += mono[k]*(n2**e)[:, None]*(((k*t**(k-1))*w) @ u)
            if e > 0: out += mono[k]*((t**k) @ w)[:, None]*(2*e*n2**(e-1))[:, None]*y
        return out
    return V, G

if __name__ == "__main__":
    sols = json.load(open(sys.argv[1])); s = sols[0]
    a = np.array(s['a']); q = np.array(s['q'])
    print('q', np.round(q, 5), 'Q', q.sum(), 'radii', np.round(np.linalg.norm(a, axis=1), 4))
    rng = np.random.default_rng(0); y = rng.normal(size=(200000, 3)); y /= np.linalg.norm(y, axis=1)[:, None]
    for l in (1, 2, 3):
        V, G = taylor_grad(a, q, l); print('degree', l, 'max |V_l| on sphere', np.abs(V(y)).max())
    V4, G4 = taylor_grad(a, q, 4); v = V4(y); g = np.linalg.norm(G4(y), axis=1)
    print('F4 on sphere: min %.4f max %.4f, fraction negative %.3f, min |grad F4| / max %.4f' % (v.min(), v.max(), (v < 0).mean(), g.min()/g.max()))

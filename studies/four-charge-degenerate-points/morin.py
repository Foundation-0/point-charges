"""Corank-one degenerate equilibria of n point charges, classified by order.
At an equilibrium x0 with Hessian kernel v, follow the curve x(t) = x0 + t v + w(t), w(t) perp v, on which the
gradient is parallel to v, and expand g(t) = v . grad V(x(t)) = g1 t + g2 t^2 + ...
The point is of type A_k when g1 = ... = g_{k-1} = 0 and g_k != 0; it then splits into at most k equilibria.
All series are truncated power series in t (numpy arrays of coefficients)."""
import numpy as np

def smul(a, b, N):
    return np.convolve(a, b)[:N+1]

def spow(a, p, N):
    """(a(t))^p for a[0] != 0, truncated at order N."""
    out = np.zeros(N+1); out[0] = a[0]**p
    for m in range(1, N+1):
        s = 0.0
        for k in range(1, m+1):
            s += (p*k - (m-k))*a[k]*out[m-k]
        out[m] = s/(m*a[0])
    return out

def grad_series(X, a, q, N):
    """X: (3, N+1) series of the curve. Returns (3, N+1) series of grad V along it."""
    G = np.zeros((3, N+1))
    for j in range(len(q)):
        d = X.copy(); d[:, 0] -= a[j]
        r2 = sum(smul(d[i], d[i], N) for i in range(3))
        f = spow(r2, -1.5, N)
        for i in range(3):
            G[i] -= q[j]*smul(d[i], f, N)
    return G

def hess(x, a, q):
    d = x - a; r2 = (d*d).sum(1); r = np.sqrt(r2)
    H = (3*(q/r**5)[:, None, None]*d[:, :, None]*d[:, None, :]).sum(0) - (q/r**3).sum()*np.eye(3)
    G = -((q/r**3)[:, None]*d).sum(0)
    return G, H

def reduced(x0, a, q, N, vref=None):
    """Returns grad at x0, g[1..N], v, transverse eigenvalues."""
    G0, H = hess(x0, a, q)
    ev, V = np.linalg.eigh(H)
    i = np.argmin(np.abs(ev)); v = V[:, i]
    if vref is not None and v @ vref < 0: v = -v
    elif vref is None:
        k = np.argmax(np.abs(v))
        if v[k] < 0: v = -v
    P = np.eye(3) - np.outer(v, v)
    others = [j for j in range(3) if j != i]
    B = V[:, others]; lam = ev[others]                      # transverse eigenbasis
    X = np.zeros((3, N+1)); X[:, 0] = x0; X[:, 1] = v
    g = np.zeros(N+1); g[1] = ev[i]
    Gs0 = G0
    for m in range(2, N+1):
        Gs = grad_series(X, a, q, m)
        R = Gs[:, m] - 0.0                                   # coefficient with w_m = 0
        # subtract the constant-term gradient contribution: Gs[:,0] = G0 (not on the curve unless equilibrium)
        wm = -B @ ((B.T @ R)/lam)
        X[:, m] = wm
        g[m] = v @ R                                         # v.H.w_m = ev[i] * v.w_m = 0
    return G0, g, v, lam

def unpack(z, n=4):
    """Gauge: a1 = 0, a2 = e1, a3 in the xy-plane, q1 = 1. z = [x0(3), a3(2), a_4..(3 each), log q_2.. (n-1)]"""
    x0 = z[:3]
    a = np.zeros((n, 3)); a[1] = [1, 0, 0]; a[2, :2] = z[3:5]
    a[3:] = z[5:5+3*(n-3)].reshape(n-3, 3)
    lq = z[5+3*(n-3):]
    return x0, a, lq

if __name__ == "__main__":
    # test: an equilibrium of the equal regular tetrahedron's neighbourhood is not corank one; test the series on a fold
    a = np.array([[0, 0, 0], [1, 0, 0], [.5, .8, 0], [.4, .3, .7]]); q = np.array([1, 1.2, .8, .5])
    x0 = np.array([.45, .3, .2])
    G0, g, v, lam = reduced(x0, a, q, 6)
    # check series against direct evaluation along the curve
    print('g', g, 'lam', lam)

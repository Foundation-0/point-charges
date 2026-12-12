"""Verify the local support-projection correction and all translated coefficients."""

from fractions import Fraction as Q
from math import gcd
from pathlib import Path


def check_window(weights, b, gamma):
    """Expand (W-bG)^2 + b²(h-γG)(kG-h)/(kγ) on projector words.

    G is the support of h. Products with G reduce to the other projector.
    The returned pair (beta, gain) certifies beta H² >= gain H.
    """
    k = len(weights)
    # The only G term has to vanish on expansion.
    a = b*b/(k*gamma)
    if b*b - a*gamma*k:
        raise ValueError('support term did not cancel')
    # Coefficients of sum_i P_i and of ordered pairs at each separation.
    coeff = [Q(0)] * k
    for i, x in enumerate(weights):
        coeff[0] += -2*b*x + a*(gamma+k)
        for j in range(i, k):
            coeff[j-i] += x*weights[j] - a
    beta = coeff[1]
    if beta <= 0 or any(beta < c for c in coeff[2:]):
        raise ValueError('negative disjoint-product remainder')
    return beta, beta - coeff[0]


def verify(lines):
    """Check the full affine range in 1/γ, including the zero-gain endpoint."""
    if len(lines) != 21:
        raise ValueError('wrong transcript length')
    for n, row in enumerate(lines[10:15], 3):
        fields = row.split()
        if fields[:2] != ['corrected', str(n)] or len(fields) != n+5:
            raise ValueError('missing corrected record')
        num, den, u, v, *w = map(int, fields[2:])
        if min(num, den, u, v, *w) <= 0 or gcd(num, den) != 1 or gcd(u, v) != 1:
            raise ValueError('invalid rationals')
        k, threshold, b = n-1, Q(num, den), Q(u, v)
        if gcd(*w) != 1 or w != [b*j*(n-j) for j in range(1, n)]:
            raise ValueError('incorrect normalisation')
        total = n*(n*n-1)//6
        if threshold != Q(k*k-1, k*(total-1)):
            raise ValueError('wrong threshold')
        if check_window(w, b, threshold)[1] or check_window(w, b, Q(k))[1] <= 0:
            raise ValueError('failed endpoint check')
        baseline = Q(6, n*(n+1))
        beta, gain = check_window(w, b, baseline)
        if gain < 0 or (gain == 0) != (n == 3):
            raise ValueError('incorrect comparison with uncorrected bound')
        print(f'n={n} threshold={threshold} gap at ordinary threshold={gain/beta}')


if __name__ == '__main__':
    verify(Path(__file__).with_name('search.txt').read_text(encoding='ascii').splitlines())

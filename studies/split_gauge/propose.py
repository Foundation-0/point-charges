"""Propose spectral bins by dense diagonalisation and cross-check pair energies.

This numerical explorer is outside the trust boundary. Only spectrum.py and
energy.py certify results. Run with the repository's NumPy dependency.
"""
import csv
from fractions import Fraction
from itertools import product
from pathlib import Path
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
import ia  # noqa: E402


def coordinates(m, tag, minimum):
    """Return all corners and pairwise squared chord intervals by subtraction."""
    signs = np.array(list(product((-1, 1), repeat=m)))
    k = m // 2
    parity = signs[:, :2*k].prod(axis=1, keepdims=True)
    tilt = parity * np.array([1]*k + [-1]*k + [0]*(m % 2))
    bounds = [Fraction(x) for x in minimum.strip('[]').split(',')]
    t = {'min': ia.const(float(sum(bounds)/len(bounds))), '1/6': ia.recip(ia.const(6)),
         't4*': ia.sub(ia.sqrt(ia.const(5)), ia.const(2)),
         't6*': ia.div(ia.sub(ia.sqrt(ia.const(7)), ia.const(2)), ia.const(3))}[tag]
    raw = ia.mul(ia.const(signs), ia.add(ia.const(1), ia.mul(ia.const(tilt), t)))
    length2 = ia.const(0)
    for j in range(m):
        length2 = ia.add(length2, ia.sqr(tuple(a[:, j:j+1] for a in raw)))
    xyz = ia.div(raw, ia.sqrt(length2))
    i, j = np.triu_indices(len(signs), 1)
    r2 = ia.const(0)
    for d in range(m):
        diff = ia.sub(tuple(a[i, d] for a in xyz), tuple(a[j, d] for a in xyz))
        r2 = ia.add(r2, ia.sqr(diff))
    return (xyz[0] + xyz[1])/2, r2


def cross_check(r2, s, energy):
    """Pairwise interval summation using only elementary ia operations."""
    inv = ia.recip(ia.sqrt(r2))
    terms = ia.const(1)
    for _ in range(s):
        terms = ia.mul(terms, inv)
    while len(terms[0]) > 1:
        a, b = (len(terms[0]) + 1) // 2, len(terms[0]) // 2
        part = ia.add(tuple(x[:b] for x in terms), tuple(x[a:] for x in terms))
        terms = tuple(np.concatenate([p, x[b:a]]) for p, x in zip(part, terms))
    lo, hi = (Fraction(float(x[0])) for x in terms)
    bounds = [Fraction(x) for x in energy.strip('[]').split(',')]
    if not lo <= bounds[0] <= bounds[-1] <= hi:
        raise ValueError('pairwise energy outside interval cross-check')


def diagonalise(x, s):
    """Assemble the ambient pair Hessian and restrict by pointwise QR frames."""
    n, m = x.shape
    q = np.linalg.qr(x[:, :, None], mode='complete')[0][:, :, 1:]
    c = x @ x.T
    np.fill_diagonal(c, 0)
    a = (s or 1)*(2-2*c)**(-s/2-1)
    np.fill_diagonal(a, 0)
    b = (s+2)*a/(2-2*c)
    v = np.einsum('nij,ki->nkj', q, x)
    diag = np.einsum('ni,nik,nil->nkl', b, v, v)
    diag -= np.einsum('ij,ij->i', a, c)[:, None, None]*np.eye(m-1)
    h = np.einsum('ij,ilk,jlm->ikjm', a, q, q)
    h += np.einsum('ij,ijk,jil->ikjl', b, v, v)
    h[np.arange(n), :, np.arange(n), :] = diag
    values = np.linalg.eigvalsh(h.reshape((n*(m-1),)*2))
    # A repeated value can straddle a rounding boundary. Offer a single
    # bin for the cluster and leave its validity to the integer checker.
    clusters = []
    for x in values*10**7:
        if not clusters or x - clusters[-1][0] >= 1:
            clusters.append([])
        clusters[-1].append(x)
    return [(round(sum(group)/len(group)), len(group)) for group in clusters]


def main():
    print('m\tt\ts\tcentres*10^7:counts')
    with (HERE / 'energy.tsv').open() as f:
        for row in csv.DictReader(f, delimiter='\t'):
            m, tag, label = int(row['m']), row['t'], row['s']
            s = 0 if label == 'log' else int(label)
            tags = [tag]
            if m != 4 and tag == '1/6':
                tags.append('min')
            for point in tags:
                x, r2 = coordinates(m, point, row['min_t'])
                if s and point != 'min':
                    cross_check(r2, s, row['E'])
                pairs = ' '.join(f'{v}:{n}' for v, n in diagonalise(x, s))
                print(m, point, label, pairs, sep='\t')


if __name__ == '__main__':
    main()

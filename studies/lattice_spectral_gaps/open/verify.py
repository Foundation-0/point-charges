"""Audit the open-chain witnesses by expanding ordered words and Gram factors."""

import json
from copy import deepcopy
from fractions import Fraction as Q
from pathlib import Path


def require(ok, message):
    if not ok:
        raise ValueError(message)


def fields(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), 'duplicate JSON field')
    return result


def rational(value):
    require(type(value) is str and str(Q(value)) == value, 'noncanonical fraction')
    return Q(value)


def reject_number(token):
    raise ValueError(f'unexpected number {token}')


def path(n):
    return [[Q(1) if i == j else Q(-1, 2) if abs(i-j) == 1 else Q(0)
             for j in range(n)] for i in range(n)]


def rank_psd(matrix):
    """Independent symmetric rank-one downdates, including singular pivots."""
    work = [row[:] for row in matrix]
    rank = 0
    for i, row in enumerate(work):
        pivot = row[i]
        require(pivot >= 0, 'negative pivot')
        if pivot == 0:
            require(not any(row[i:]), 'nonzero row at zero pivot')
            continue
        rank += 1
        for j in range(i+1, len(work)):
            for k in range(i+1, len(work)):
                work[j][k] -= work[j][i]*row[k]/pivot
    return rank


def check_window(s, record):
    require(set(record) == {'size', 'ldl', 'atoms'} and type(record['size']) is int
            and record['size'] == s, 'window')
    factors = record['ldl']
    require(set(factors) == {'pivots', 'lower', 'border'}, 'LDL fields')
    pivots, lower, border = [list(map(rational, factors[key]))
                             for key in ('pivots', 'lower', 'border')]
    require(len(pivots) == len(border) == s and min(pivots) > 0
            and len(lower) == s-1, 'LDL shape')
    # L with its last column deleted, since the support pivot is zero.
    rows = [[Q(int(i == j)) for j in range(s)] for i in range(s)]
    for i, value in enumerate(lower):
        rows[i+1][i] = value
    rows.append(border)
    gram = [[sum(x*y*d for x, y, d in zip(u, v, pivots)) for v in rows] for u in rows]
    total = Q(s*(s+1)*(s+2), 6)
    block = path(s)
    require(gram == [r + [1] for r in block] + [[1]*s + [total]], 'LDL identity')
    require(rank_psd(gram) == s, 'support rank')
    defect = [[entry - 1/total for entry in row] for row in block]
    require(rank_psd(defect) == s-1, 'Schur rank')
    require(sum(map(sum, block)) == 1 and rank_psd([[Q(1), Q(s)], [Q(s), Q(s*s)]]) == 1,
            'uniform square')
    atoms = [(rational(location), rational(mass)) for location, mass in record['atoms']]
    require(len(atoms) == min(2, s) and atoms[-1][0] == s, 'upper support')
    require(all(0 < point <= s and mass >= 0 for point, mass in atoms), 'dual masses')
    require([sum(p**j * mass for p, mass in atoms) for j in range(3)] == [total, s, 1],
            'dual scalar moments')
    return total, min(p for p, _ in atoms)


def expansion(m, weights, mode, gap, threshold, end, multipliers):
    """Compare every coefficient with beta H² - gain H, including both ends."""
    k = len(weights)
    a = 1/(k*gap) if mode in ('corrected', 'relaxed') else Q(0)
    actual = [[Q(0)] * m for _ in range(m)]
    for start in range(1-k, m):
        edges = range(max(start, 0), min(start+k, m))
        s = len(edges)
        if mode == 'relaxed' and s == 1:
            continue
        b, local = (multipliers[s-2], end) if mode == 'relaxed' and s < k else (Q(1), gap)
        # p(z) = a(z-local)(s-z) + r(z-local) on the actual support.
        r = b*b/local - a*s
        require(0 < local <= s and min(r, a) >= 0, 'invalid spectral multiplier')
        require(b*b - a*local*s - r*local == 0, 'uncancelled support')
        for i in edges:
            wi = weights[i-start]
            actual[i][i] += a*(s + local) + r - 2*b*wi
            for j in edges:
                actual[i][j] += wi*weights[j-start] - a
    beta = actual[0][1]
    require(beta > 0, 'scale')
    slope = {'uniform': Q(k), 'weighted': Q(k),
             'corrected': k - Q(1, k), 'relaxed': 1 - Q(1, k)}[mode]
    gain = slope*(1/threshold - 1/gap)
    for i, row in enumerate(actual):
        for j, coefficient in enumerate(row):
            if i == j:
                slack = beta - gain - coefficient
                require(slack >= 0 if mode == 'relaxed' else slack == 0, 'diagonal')
                if mode == 'relaxed' and min(i, m-1-i) < k-1:
                    require(slack > 0, 'strict end slack')
            elif abs(i-j) == 1:
                require(coefficient == beta, 'overlapping term')
            else:
                require(coefficient < beta, 'strict disjoint slack')
    return gain/beta


def check_chain(n, record, windows):
    k = n-1
    require(set(record) == {'sites', 'uniform', 'weighted', 'corrected', 'profile', 'ends'}
            and type(record['sites']) is int and record['sites'] == n, 'chain')
    profile = list(map(rational, record['profile']))
    require(profile == [j*(n-j) for j in range(1, n)], 'stationary profile')
    uniform, weighted, corrected = [rational(record[name])
                                    for name in ('uniform', 'weighted', 'corrected')]
    ends = record['ends']
    require(set(ends) == {'gap', 'multipliers'}, 'end fields')
    end = rational(ends['gap'])
    multipliers = list(map(rational, ends['multipliers']))
    require(len(multipliers) == k-2 and 0 < end < corrected < weighted < uniform, 'ordering')
    for s, (total, low) in enumerate(windows[:k], start=1):
        require(uniform*s <= 1 and weighted*total <= s and corrected <= low,
                'dual not feasible')
    require(uniform*k == 1 and weighted*sum(profile) == k and corrected == windows[k-1][1],
            'bulk sharpness')

    # Sign of 2/(k + sqrt(k² + binom(k,3))) - q for q < 2/k.
    def compare(q):
        require(0 < q < Q(2, k), 'comparison branch')
        return (2/q - k)**2 - k*k - Q(k*(k-1)*(k-2), 6)

    lower = (3245, 2360, 1832, 1483)[n-4]
    require(compare(Q(lower, 10000)) > 0 > compare(Q(lower+1, 10000)), 'LM bracket')
    require(compare(weighted) > 0 > compare(uniform), 'LM ordering')
    for m in range(k, 2*k+2):
        obstruction = path(m)
        require(rank_psd(obstruction) == m and sum(map(sum, obstruction)) == 1, 'path dual')
        for mode, threshold in (('uniform', uniform), ('weighted', weighted),
                                ('corrected', corrected), ('relaxed', corrected)):
            weights = [Q(k)]*k if mode == 'uniform' else profile
            for gap in (threshold, Q(1)):
                expansion(m, weights, mode, gap, threshold, end, multipliers)
    gain = expansion(2*k, profile, 'corrected', weighted, corrected, end, multipliers)
    require(gain > 0, 'no gain')
    return (f'n={n} uniform={uniform} weighted={weighted} corrected={corrected} '
            f'end={end} gap_at_weighted={gain} dual_ranks={k},{k-1}')


def verify(data):
    require(set(data) == {'windows', 'chains'} and len(data['windows']) == 6
            and len(data['chains']) == 4, 'certificate shape')
    windows = [check_window(size, item) for size, item in enumerate(data['windows'], 1)]
    return [check_chain(n, item, windows) for n, item in enumerate(data['chains'], 4)]


def reject_corruptions(data):
    for route, value in [
        (('windows', 2, 'ldl', 'lower', 0), '1/2'),
        (('windows', 4, 'atoms', 1, 1), '0'),
        (('chains', 0, 'profile', 1), '5'),
        (('chains', 0, 'corrected'), '7/27'),
        (('chains', 0, 'ends', 'gap'), '1/100'),
        (('chains', 0, 'ends', 'multipliers', 0), '1'),
    ]:
        changed = deepcopy(data)
        node = changed
        for key in route[:-1]:
            node = node[key]
        node[route[-1]] = value
        try:
            verify(changed)
        except ValueError:
            continue
        raise RuntimeError('accepted corrupted certificate')


if __name__ == '__main__':
    source = Path(__file__).with_name('witness.json')
    payload = json.loads(source.read_text(encoding='ascii'), object_pairs_hook=fields,
                         parse_float=reject_number, parse_constant=reject_number)
    print(*verify(payload), sep='\n')
    reject_corruptions(payload)
    print('open chains passed six rejection checks')

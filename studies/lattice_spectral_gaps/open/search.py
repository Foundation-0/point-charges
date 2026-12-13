"""Construct rational open-chain witnesses and search for smaller edge gaps."""

import json
from fractions import Fraction as Q


def stationary(size):
    """Eliminate the path matrix against ones and back-substitute."""
    pivots, rhs, lower = [Q(1)], [Q(1)], []
    for _ in range(1, size):
        multiplier = -1 / (2 * pivots[-1])
        lower.append(multiplier)
        pivots.append(1 + multiplier / 2)
        rhs.append(1 - multiplier * rhs[-1])
    border = [y/d for y, d in zip(rhs, pivots)]
    profile = border.copy()
    for i in reversed(range(size - 1)):
        profile[i] -= lower[i] * profile[i+1]
    return profile, dict(pivots=pivots, lower=lower, border=border)


def dual(s):
    x, factors = stationary(s)
    total = sum(x)
    if s == 1:
        atoms = [[Q(1), Q(1)]]
    else:
        # Match mass, mean and second moment, fixing the upper atom at s.
        low = (s*s - 1) / (s * (total - 1))
        high_mass = (s - low * total) / (s - low)
        atoms = [[low, total - high_mass], [Q(s), high_mass]]
    return dict(size=s, ldl=factors, atoms=atoms)


def edge_search(x, threshold):
    """Fit suffixes from the innermost edge outwards on a hundredth grid."""
    k = len(x)
    a = 1 / (k * threshold)
    linear = 1 / threshold + Q(1, k)
    for denominator in range(2, 101):
        num = (denominator * threshold.numerator - 1) // threshold.denominator
        if num == 0:
            continue
        end = Q(num, denominator)
        delta = [Q(0)] * k
        delta[1] = -(x[0]**2 - a - 2*x[0] + linear)  # Drop the singleton.
        chosen = []
        for size in reversed(range(2, k)):
            for hundredths in reversed(range(1, 101)):
                b = Q(hundredths, 100)
                v = b*b / end + a*end
                if b*b < size*a*end or delta[size] + v - linear + 2*(1-b)*x[0] >= 0:
                    continue
                chosen.append(b)
                for i in range(1, size+1):
                    delta[i] += v - linear + 2*(1-b)*x[size-i]
                break
            else:
                break
        else:
            if delta[1] < 0:
                return dict(gap=end, multipliers=chosen[::-1])
    raise ArithmeticError('no edge witness')


def row(k):
    x, _ = stationary(k)
    energy = sum(u*u for u in x) - sum(u*v for u, v in zip(x, x[1:]))
    demand = 2*sum(x) - energy
    weighted = k / demand
    corrected = (k - Q(1, k)) / (demand - 1)
    return dict(sites=k+1, profile=x, uniform=Q(1, k), weighted=weighted,
                corrected=corrected, ends=edge_search(x, corrected))


if __name__ == '__main__':
    result = dict(windows=[dual(s) for s in range(1, 7)],
                  chains=[row(k) for k in range(3, 7)])
    print(json.dumps(result, default=str, indent=2))

"""Independent finite check of the downward transfer used by the certificate."""
from itertools import product


def check(ok, detail):
    if not ok:
        raise ArithmeticError(detail)


def lower_coefficients(q):
    """Return b_0..b_25 for one fixed exponent of the other variables."""
    check(len(q) == 26, 'coefficient length')
    b = [0] * 27
    for k in range(25, -1, -1):
        b[k] = q[k] + 2 * min(0, b[k + 1])
    return b[:-1]


def evaluate(coefficients, a):
    return sum(c * a**k for k, c in enumerate(coefficients))


def main():
    # Every branch of the recurrence is exercised by alternating blocks of
    # negative and positive coefficients. Exact integer arithmetic is used.
    base = [-17, 9, -11, 4, -3, 23, -29, 2, 31, -7, 5, -13, 37]
    checked = 0
    for signs in product((-1, 1), repeat=5):
        q = [(base[(k + sum(signs)) % len(base)] * (1 if k % 7 else signs[k % 5]))
             for k in range(26)]
        b = lower_coefficients(q)
        lowered = [b[0]] + [max(0, b[k]) for k in range(1, 26)]
        for a in range(3):
            check(evaluate(q, a) >= evaluate(lowered, a), ('transfer', signs, a))
            checked += 1
    # Boundary cases: a zero tail, a strictly negative tail and a positive tail.
    for tail in (0, -19, 19):
        q = [0] * 25 + [tail]
        b = lower_coefficients(q)
        lowered = [b[0]] + [max(0, b[k]) for k in range(1, 26)]
        for a in range(3):
            check(evaluate(q, a) >= evaluate(lowered, a), ('boundary', tail, a))
            checked += 1
    print('downward transfer checks', checked, 'PASS')


if __name__ == '__main__':
    main()

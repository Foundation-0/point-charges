"""Verify finite-window spin projectors and gap certificates using rational LDL."""

from fractions import Fraction as Q
from itertools import product
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


# At fixed magnetisation the maximal-spin projector has rank one.
# Components follow by lowering the all-up vector in the product basis.
LOCAL = {
    "AKLT": ((1,), (1, 1), (1, 2, 1), (1, 1), (1,)),
    "MG": ((1,), (1, 1, 1), (1, 1, 1), (1,)),
}


def sectors(model, n):
    """Generate sparse projector rows in each digit-sum sector up to spin flip."""
    base, width = (3, 2) if model == "AKLT" else (2, 3)
    local = {}
    for digit_sum, vector in enumerate(LOCAL[model]):
        words = [w for w in product(range(base), repeat=width) if sum(w) == digit_sum]
        norm = sum(x*x for x in vector)
        require(len(words) == len(vector), "wrong local multiplicity")
        for a, x in zip(words, vector):
            local[a] = [(b, Q(x*y, norm)) for b, y in zip(words, vector)]

    states = list(product(range(base), repeat=n))
    for total in range(n*(base-1)//2, -1, -1):
        basis = [w for w in states if sum(w) == total]
        index = {w: i for i, w in enumerate(basis)}
        projectors = []
        for j in range(n-width+1):
            rows = []
            for w in basis:
                rows.append([(index[w[:j]+v+w[j+width:]], x)
                             for v, x in local[w[j:j+width]]])
            projectors.append(rows)
        yield projectors, [index[w[::-1]] for w in basis]


def psd(matrix):
    """Store D and D Lᵀ above the diagonal, then reconstruct the original Gram."""
    size = len(matrix)
    diagonal = [matrix[i][i] for i in range(size)]
    for i, row in enumerate(matrix):
        d = row[i]
        require(isinstance(d, Q), "inexact pivot")
        if d < 0 or (not d and any(row[i+1:])):
            return False
        if d:
            for j in range(i+1, size):
                if row[j]:
                    factor = row[j] / d
                    for k in range(j, size):
                        matrix[j][k] -= factor * row[k]
    # The lower triangle still holds the original off-diagonal entries.
    for i in range(size):
        for j in range(i+1):
            entry = sum(matrix[k][i]*matrix[k][j]/matrix[k][k]
                        for k in range(j+1) if matrix[k][k])
            require(entry == (diagonal[i] if i == j else matrix[i][j]),
                    "LDL reconstruction failed")
    return True


def local_psd(sector, mask):
    """Build the product sum and check both reflection parities by congruence."""
    projectors, reverse = sector
    size = len(reverse)
    matrix = [[Q(0)]*size for _ in range(size)]
    for i, left in enumerate(projectors):
        for j, right in enumerate(projectors):
            coeff = mask[i][j]
            for x, sparse in enumerate(left):
                for y, a in sparse:
                    for z, b in right[y]:
                        matrix[x][z] += coeff*a*b
    for i, row in enumerate(matrix):
        for j, x in enumerate(row):
            require(x == matrix[j][i] == matrix[reverse[i]][reverse[j]],
                    "symmetry or reflection mismatch")
    for sign in (-1, 1):
        pairs = [(i, j) for i, j in enumerate(reverse)
                 if i < j or (i == j and sign == 1)]
        block = [[matrix[i][k] + sign*matrix[i][l] for k, l in pairs]
                 for i, _ in pairs]
        if not psd(block):
            return False
    return True


def open_mask(k, gap):
    """H² − gap H, with each diagonal product reduced using idempotence."""
    return [[Q(1) - (gap if i == j else 0) for j in range(k)] for i in range(k)]


def split_mask(k, data):
    """Expand outer coefficients towards the centre of each superdiagonal."""
    expected = 1 + (k+1)//2 + sum((i-1)//2 for i in range(1, k))
    require(len(data) == expected, "wrong coefficient count")
    it = iter(data)
    den = next(it)
    require(den > 0, "bad scale")
    bands = []
    for size in range(k-1, 0, -1):
        edge = [Q(next(it), den) for _ in range((size-1)//2)]
        width = size-2*len(edge)
        bands.append(edge + [(Q(1)-2*sum(edge))/width]*width + edge[::-1])
    diag = [Q(x, den) for x in it]
    require(len(diag) == (k+1)//2, "wrong diagonal count")
    bands.insert(0, diag + diag[:k//2][::-1])
    require(all(sum(row) == 1 for row in bands[1:]), "wrong pair total")
    return [[bands[abs(j-i)][min(i, j)] for j in range(k)] for i in range(k)]


def uniform_mask(k, gap):
    """Same translated totals, shared equally among all pairs at each distance."""
    return [[Q(1, k-abs(i-j)) if i != j else (1-gap)/k
             for j in range(k)] for i in range(k)]


def six_site_dual(sector):
    """Bound every four-term MG mask with a positive combination of three tests."""
    projectors, reverse = sector
    rays = (
        (1, (-533, 10000, -6883, -4076, -6943, 0, 3028, 6457, -4006, 2953)),
        (-1, (-8, 5010, -2610, -1396, -7335, 0, 10000, 4945, 1302, 0)),
        (-1, (-1, 5001, -2602, -1426, -7395, 0, 10000, 4997, 1420, 0)),
    )
    moments = []
    for sign, entries in rays:
        v = [0]*len(reverse)
        reps = [(i, j) for i, j in enumerate(reverse) if i < j]
        require(len(reps) == len(entries), "wrong reflection sector")
        for (i, j), x in zip(reps, entries):
            v[i], v[j] = x, sign*x
        lifted = [[sum(a*v[j] for j, a in row) for row in p] for p in projectors]
        moments.append([[sum(a*b for a, b in zip(x, y)) for y in lifted] for x in lifted])

    # Equalise the diagonal and first off-diagonal using the cross product.
    u = [m[0][0]-m[1][1] for m in moments]
    w = [m[0][1]-m[1][2] for m in moments]
    weights = [u[i-2]*w[i-1] - w[i-2]*u[i-1] for i in range(3)]
    if weights[0] < 0:
        weights = [-x for x in weights]
    require(min(weights) > 0, "nonpositive dual coefficient")
    kernel = [[sum(t*m[i][j] for t, m in zip(weights, moments))
               for j in range(4)] for i in range(4)]
    r = kernel[0]
    require(all(kernel[i][j] == r[abs(i-j)] for i in range(4) for j in range(4)),
            "dual moments must be constant along each diagonal")
    require(r[0] > 0 and r[3] >= 0, "bad dual normalisation or commuting pair")
    bound = 1 + 2*sum(r[1:])/r[0]
    require(bound < Q(-23, 1000), "insufficient obstruction")
    print("MG 6 upper bound on all quadratic masks", bound)


# Lower endpoints in units of 1/10000, with excluded upper endpoint one unit up.
OPEN = {"AKLT": (5000, 4489, 4132, 3984), "MG": (10000, 6666, 4029, 4071)}
# Upper tests for the equally shared mask and certified split gains, in thousandths.
GAINS = {("AKLT", 4): (219, 282), ("AKLT", 5): (243, 340), ("AKLT", 6): (267, 344),
         ("MG", 6): (-57, -26), ("MG", 7): (-110, 65), ("MG", 8): (22, 104)}


def verify(lines=None):
    """Check the model rows in a search transcript and the short-window data."""
    masks = {}
    if lines is None:
        lines = Path(__file__).with_name("search.txt").read_text(encoding="ascii").splitlines()
    for line in lines:
        model, length, *data = line.split()
        if model in LOCAL:
            key = model, int(length)
            require(key not in masks, "duplicate spin certificate")
            masks[key] = list(map(int, data))
    require(masks.keys() == GAINS.keys(), "incomplete spin certificates")

    for model, gaps in OPEN.items():
        for n in range(3, 7 if model == "AKLT" else 9):
            windows = list(sectors(model, n))
            k = len(windows[0][0])
            if n <= 6:
                lo, hi = (Q(gaps[n-3]+i, 10000) for i in (0, 1))
                require(all(local_psd(s, open_mask(k, lo)) for s in windows), "open lower")
                require(not local_psd(windows[0], open_mask(k, hi)), "open upper")
                print(model, n, "open gap in", f"[{lo}, {hi})")
            if (model, n) in masks:
                mask = split_mask(k, masks[model, n])
                limit, target = (Q(x, 1000) for x in GAINS[model, n])
                gap = 1 - sum(mask[i][i] for i in range(k))
                require(gap == target > limit, "wrong split bound")
                require(all(local_psd(s, mask) for s in windows), "invalid local certificate")
                require(not local_psd(windows[0], uniform_mask(k, limit)), "uniform upper")
                print(model, n, "uniform below", limit, "split coefficient", gap)
            if (model, n) == ("MG", 6):
                six_site_dual(windows[0])


if __name__ == "__main__":
    verify()

"""Independent identities and rejection cases for the determinant and its jets."""
import ast
import sys
from fractions import Fraction as Q
from itertools import permutations
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
from atiyah import SPATIAL, determinant, require
from audit_search import dyadic
from gaussian import ONE, ZERO, conj, det, exact_div, norm2
from dyadic import S, Interval
from stationary import certify, enclosure, evaluate, seeds


def contains(interval, x):
    require(interval.lo <= S*x <= interval.hi, "missed exact control")


def rejects(function, *args):
    try:
        function(*args)
    except (ArithmeticError, TypeError):
        return
    raise ArithmeticError(f"{function.__name__} accepted invalid input")


def triangle_derivatives():
    # For (0,0), (1,0), (1/2,y), write D = f(r), r² = 1/4+y².
    # The triangle formula gives f = 1 + 1/(4r) - 1/(8r²).
    y, r = Q(3, 8), Q(5, 8)
    f = 1 + 1/(4*r) - 1/(8*r*r)
    fr = (1-r)/(4*r**3)
    frr = (2*r-3)/(4*r**4)
    fy = fr*y/r
    fyy = frr*(y/r)**2 + fr/(4*r**3)
    points = [(0, 0, 0), (1, 0, 0), (Q(1, 2), y, 0)]
    jet = evaluate(points, 0, [(2, 1)])
    contains(jet.v, f*f)
    contains(jet.g[0], 2*f*fy)
    contains(jet.h[0], 2*(fy*fy + f*fyy))
    # The mixed derivative along altitude and scale can also be tested by
    # homogeneity. Euler's identity implies H x = -gradient.
    axes = [(i, j) for i in (1, 2) for j in (0, 1)]
    full = evaluate(points, 0, axes)
    p = [Q(1), Q(0), Q(1, 2), y]
    for i in range(4):
        lo, hi = full.g[i].lo, full.g[i].hi
        for j, t in enumerate(p):
            a, b = sorted((i, j))
            z = full.h[a*4 - a*(a+1)//2 + b]
            lo, hi = lo + t*z.lo, hi + t*z.hi
        require(lo <= 0 <= hi, "mixed derivative identity")


def source_checks():
    for path in Path(__file__).resolve().parent.glob("*.py"):
        tree = ast.parse(path.read_text(encoding="utf-8"))
        for node in ast.walk(tree):
            require(not isinstance(node, ast.Assert), f"optimisation-sensitive check in {path.name}")
            if path.name != "as_replay.py":
                if isinstance(node, ast.Constant):
                    require(type(node.value) not in (float, complex), "inexact literal")
                if isinstance(node, ast.Call) and isinstance(node.func, ast.Name):
                    require(node.func.id not in ("float", "complex"), "inexact conversion")


def main():
    source_checks()
    triangle_derivatives()
    require(det([[ZERO, ONE], [(1, 2), ONE]]) == (-1, -2), "pivot exchange")
    require(det([[ONE, ONE], [ONE, ONE]]) == ZERO, "singular determinant")
    for n in (3, 4, 5):
        sites = SPATIAL[:n]
        d = determinant(sites)
        contains(enclosure(sites), norm2(d))
        require(determinant([(x, -y, z) for x, y, z in sites]) == conj(d), "reflection")
        for order in permutations(sites):
            require(determinant(order) == d, "permutation")
    rejects(exact_div, ONE, (1, 1))
    rejects(det, [[("1", 0)]])
    rejects(determinant, [(0, 0, 0)]*3)
    rejects(determinant, [(0, 0, 0), (1, 1, 0)])
    rejects(Interval(-1, 1).reciprocal)
    rejects(dyadic, "7ff0000000000000")
    _, triangle, _ = next(seeds())
    rejects(certify, triangle[:2] + [(1, 1, 0)], Q(1, 2**44))
    rejects(certify, triangle, Q(1, 2))
    print("determinant, derivative and rejection controls passed")


if __name__ == "__main__":
    main()

"""Regression tests and planted failures. Run directly in isolated mode."""

import sys
import unittest
from dataclasses import replace
from fractions import Fraction as Q
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import catalog
import verify as v

SIGNS = [1, 1, 1, 1, 1, -1]
OCTA = [1, 0, 1, -1, 0, 0, -1, 0, 0]


class Study(unittest.TestCase):
    def test_catalog(self):
        catalog.check()

    def test_rounding(self):
        for a in (Q(-1, 3), Q(0), Q(9, 11), Q(2)):
            for b in (Q(-7, 5), Q(8, 7)):
                x, y = v.Interval.enclose(a, a), v.Interval.enclose(b, b)
                for z, q in [(x+y, a+b), (x-y, a-b), (x*y, a*b), (x*y.reciprocal(), a/b)]:
                    lo, hi = z.bounds()
                    self.assertLessEqual(lo, q)
                    self.assertGreaterEqual(hi, q)
        for k in range(1, 80):
            a = Q(k, 31)
            x = v.Interval.enclose(a, a)
            lo, hi = x.power(Q(3, 8)).bounds()
            self.assertLessEqual(lo**8, a**3)
            self.assertGreaterEqual(hi**8, a**3)
        with self.assertRaises(ValueError):
            v.Interval.enclose(-1, 1).reciprocal()
        with self.assertRaises(ValueError):
            v.ONE.power(Q(1, 3))

    def test_octahedron(self):
        sites = v.chart(3, SIGNS, OCTA, Q(0))
        g, H, energy, _ = v.derivatives(sites, 2, 9)
        self.assertEqual(energy.bounds(), (Q(27, 4),)*2)
        self.assertEqual([x.bounds() for x in g], [(0, 0)] * 9)
        # Bending one equatorial vertex at unit speed contributes 1/8
        # from its antipode and 2 from its orthogonal neighbours, before /s.
        self.assertEqual(H[0][0].bounds(), (Q(17, 16),)*2)
        self.assertEqual(v.certify(3, 2, SIGNS, OCTA, catalog.RADIUS).index, 0)
        log_e = v.derivatives(sites, 0, 9)[2]
        # 12 pairs of length sqrt(2), 3 diameters. Bound -9 log 2.
        lo, hi = log_e.bounds()
        self.assertTrue(Q("-6.238324625040") < lo <= hi < Q("-6.238324625039"))

    def test_missing_rotation_constraint(self):
        # Keep x0 fixed but let x1 turn. The axial SO(2) orbit has
        # derivative (-u2, u1) at each site, including the opposite pole.
        c = [1, 0, 0, 1, -1, 0, 0, -1, 0, 0]
        sites = v.chart(3, SIGNS, c, Q(0), unpin=True)
        g, H, _, _ = v.derivatives(sites, 2, 10)
        tangent = [t for x, y in zip(c[::2], c[1::2]) for t in (-y, x)]
        self.assertIn(1, tangent)
        self.assertEqual([x.bounds() for x in g], [(0, 0)] * 10)
        null = [v.Interval.enclose(x, x) for x in tangent]
        self.assertEqual([v.dot(row, null).bounds() for row in H], [(0, 0)] * 10)
        # Every preconditioner fixes this mode in I-CH. Exercise one.
        C = [[v.U if i == j else 0 for j in range(10)] for i in range(10)]
        with self.assertRaisesRegex(ValueError, "no contraction"):
            v.krawczyk(C, g, H, catalog.RADIUS)

    def test_invalid_boxes(self):
        first = (catalog.HERE / "boxes.txt").read_text().splitlines()[0]
        b = catalog.Box.parse(first)
        with self.assertRaisesRegex(ValueError, "wrong Morse"):
            replace(b, index=1).check()
        with self.assertRaisesRegex(ValueError, "unseparated"):
            catalog.replay([first, first])
        with self.assertRaisesRegex(ValueError, "escapes"):
            replace(b, center=(b.center[0] + Q(1, 10**7), *b.center[1:])).check()
        with self.assertRaisesRegex(ValueError, "collision"):
            v.certify(3, 2, SIGNS, [1, 1, 0, *OCTA[3:]], catalog.RADIUS)
        with self.assertRaisesRegex(ValueError, "frame"):
            v.certify(3, 2, SIGNS, [0, *OCTA[1:]], catalog.RADIUS)
        for bad in (Q(-1), Q(1, 3), True, "1"):
            with self.assertRaises(ValueError):
                v.certify(3, bad, SIGNS, OCTA, catalog.RADIUS)

    def test_inertia(self):
        self.assertEqual(v.inertia([[v.ZERO, v.ONE], [v.ONE, v.ZERO]]), 1)
        with self.assertRaisesRegex(ValueError, "unresolved inertia"):
            v.inertia([[v.ZERO]])
        with self.assertRaisesRegex(ValueError, "no contraction"):
            v.krawczyk([[0]], [v.ZERO], [[v.ONE]], Q(1))


if __name__ == "__main__":
    unittest.main()

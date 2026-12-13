"""Negative controls for the exact checkers and a structural purity check."""
import ast
from fractions import Fraction as Q
from pathlib import Path
import sys
import unittest

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
import corrected
import energy
import kernels
import spectrum
import spin


class TestCertificates(unittest.TestCase):
    def setUp(self):
        self.lines = (HERE / 'search.txt').read_text(encoding='ascii').splitlines()

    def test_no_floating_point_or_assertions(self):
        for module in (energy, spectrum, corrected, kernels, spin):
            tree = ast.parse(Path(module.__file__).read_text(encoding='utf-8'))
            for node in ast.walk(tree):
                self.assertNotIsInstance(node, ast.Assert)
                if isinstance(node, ast.Constant):
                    self.assertNotIsInstance(node.value, (float, complex))
                if isinstance(node, ast.Name):
                    self.assertNotIn(node.id, ('float', 'complex', 'numpy', 'propose'))

    def test_bad_weights(self):
        self.lines[2] = 'threshold 5 1 5 2 3 2 3'
        with self.assertRaises(ValueError):
            kernels.verify(self.lines)

    def test_wrong_threshold(self):
        self.lines[10] = 'corrected 3 1 3 1 2 1 1'
        with self.assertRaises(ValueError):
            corrected.verify(self.lines)

    def test_singular_gram(self):
        bad = [[Q(0), Q(1)], [Q(1), Q(1)]]
        self.assertFalse(spin.psd(bad))
        with self.assertRaises(ValueError):
            kernels.psd_rank(bad)

    def test_spin_mask_with_correct_trace(self):
        self.lines[15] = 'AKLT 5 1000 500 64 266'
        with self.assertRaisesRegex(ValueError, 'invalid local certificate'):
            spin.verify(self.lines)

    def test_missing_mask(self):
        with self.assertRaises(ValueError):
            spin.verify(self.lines[:-1])

    def test_shifted_spectrum(self):
        row = (HERE / 'spectrum.tsv').read_text(encoding='ascii').splitlines()[1]
        bins = [tuple(map(int, item.split(':'))) for item in row.split('\t')[-1].split()]
        v, n = bins[0]
        bins[0] = v-10, n
        with self.assertRaisesRegex(ValueError, 'uncertified eigenvalue counts'):
            spectrum.verify_bins(3, '1/6', 0, bins)

    def test_invalid_box(self):
        with self.assertRaises(ValueError):
            energy.evaluate(4, Q(1), 2)
        with self.assertRaises(ValueError):
            energy.Interval(Q(1), Q(0))
        with self.assertRaises(ValueError):
            spectrum.minimum_box(6, 2, [Q(21, 100), Q(22, 100)])

    def test_rational_reconstruction(self):
        self.assertEqual(energy.evaluate(6, Q(4, 19), 2)[0],
                         energy.box(Q(3077171841882636, 2554029179275)))
        self.assertEqual(energy.evaluate(6, Q(1, 6), 2)[0],
                         energy.box(Q(14609956123748, 12117936425)))


if __name__ == '__main__':
    unittest.main()

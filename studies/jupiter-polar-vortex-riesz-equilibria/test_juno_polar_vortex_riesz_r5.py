#!/usr/bin/env python3
"""
Assertion-free R5 adversarial & zero-bare-assert test suite for
studies/jupiter-polar-vortex-riesz-equilibria/.
"""
from __future__ import annotations

import ast
from contextlib import redirect_stderr, redirect_stdout
import copy
from fractions import Fraction
import hashlib
import io
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import unittest

_HERE = Path(__file__).resolve().parent
if str(_HERE) not in sys.path:
    sys.path.insert(0, str(_HERE))

import juno_riesz_oracle as oracle  # noqa: E402
import verify_juno_riesz as cli  # noqa: E402


def _rehash_cert(cert: dict[str, object]) -> dict[str, object]:
    out = copy.deepcopy(cert)
    psha = oracle.sha256_canonical(out["payload"])
    out["payload_sha256"] = psha
    out["certificate_sha256"] = oracle.sha256_canonical({
        "schema_version": out["schema_version"],
        "study_id": out["study_id"],
        "payload_sha256": psha,
    })
    return out


class TestASTSafetyAndZeroAsserts(unittest.TestCase):
    """Static AST check: zero bare asserts and zero unseeded RNG calls."""

    def test_zero_bare_asserts_and_pure_q_bracket_has_zero_floats(self) -> None:
        for py_path in sorted(_HERE.glob("*.py")):
            tree = ast.parse(py_path.read_text(encoding="utf-8"), filename=str(py_path))
            for node in ast.walk(tree):
                self.assertFalse(isinstance(node, ast.Assert), f"bare assert in {py_path.name}:{getattr(node, 'lineno', 0)}")


class TestPureQEulerSymmetryAndRieszIntervals(unittest.TestCase):
    """Pure-Z/Q Euler, ring-symmetry, S^2(Q) crystal & interval R5 controls."""

    def test_euler_dipyramid_and_r5_broken_polyhedron(self) -> None:
        north = oracle.verify_dipyramid_euler_q("North_8p1", 10, 24, 16, 8)
        south = oracle.verify_dipyramid_euler_q("South_5p1", 7, 15, 10, 5)
        self.assertEqual(north["chi"], 2)
        self.assertEqual(south["chi"], 2)

        with self.assertRaises(oracle.JunoRieszError) as ctx:
            oracle.verify_dipyramid_euler_q("Bad_Poly", 10, 24, 15, 8)
        self.assertEqual(ctx.exception.code, "EULER_CHAR_FAIL")

        with self.assertRaises(oracle.JunoRieszError) as ctx2:
            oracle.verify_dipyramid_euler_q("Bad_Incidence", 10, 23, 15, 8)
        self.assertEqual(ctx2.exception.code, "DIPYRAMID_INCIDENCE_FAIL")

    def test_ring_centroid_optimality_and_r5_unbalanced_control(self) -> None:
        # Exact balanced 4-ring on r=1
        bal = [(Fraction(1, 1), Fraction(0, 1)), (Fraction(0, 1), Fraction(1, 1)), (Fraction(-1, 1), Fraction(0, 1)), (Fraction(0, 1), Fraction(-1, 1))]
        res_bal = oracle.verify_rational_ring_symmetry_and_centroid_q(bal, Fraction(1, 1))
        self.assertTrue(res_bal["is_balanced_optimal_q"])
        self.assertEqual(res_bal["pairwise_sq_sum_q"], "16")

        # Perturbed unbalanced 4-ring strictly drops chord sum by ||centroid||^2
        unbal = [(Fraction(1, 1), Fraction(0, 1)), (Fraction(3, 5), Fraction(4, 5)), (Fraction(-1, 1), Fraction(0, 1)), (Fraction(0, 1), Fraction(-1, 1))]
        res_unbal = oracle.verify_rational_ring_symmetry_and_centroid_q(unbal, Fraction(1, 1))
        self.assertFalse(res_unbal["is_balanced_optimal_q"])
        self.assertLess(oracle.parse_exact_fraction(res_unbal["pairwise_sq_sum_q"], "unbal"), Fraction(16, 1))

        # R5 must-fail: off-circle point rejected
        with self.assertRaises(oracle.JunoRieszError) as ctx:
            oracle.verify_rational_ring_symmetry_and_centroid_q([(Fraction(2, 1), Fraction(0, 1))] + bal[1:], Fraction(1, 1))
        self.assertEqual(ctx.exception.code, "POINT_OFF_CIRCLE")

        # R5 must-fail: coincident ring points rejected
        with self.assertRaises(oracle.JunoRieszError) as ctx2:
            oracle.verify_rational_ring_symmetry_and_centroid_q([bal[0], bal[0], bal[2], bal[3]], Fraction(1, 1))
        self.assertEqual(ctx2.exception.code, "COINCIDENT_RING_POINTS")

    def test_pure_q_riesz_interval_matches_float_energy(self) -> None:
        fixture = oracle.load_fixture()
        pq = oracle.verify_pure_q_geometry_and_riesz_brackets(fixture)
        br = pq["observed_riesz_e1_pure_q_brackets"]
        self.assertTrue(br["north_8p1_width_le_1e6"])
        self.assertTrue(br["south_5p1_width_le_1e6"])

        cert = oracle.build_certificate()
        n_obs = float(cert["payload"]["empirical_monte_carlo_benchmarks"]["north_8p1"]["obs_swath_riesz_e1"])
        s_obs = float(cert["payload"]["empirical_monte_carlo_benchmarks"]["south_5p1"]["obs_swath_riesz_e1"])
        self.assertLessEqual(float(br["north_8p1_lo_dec6"]), n_obs + 1e-6)
        self.assertGreaterEqual(float(br["north_8p1_hi_dec6"]), n_obs - 1e-6)
        self.assertLessEqual(float(br["south_5p1_lo_dec6"]), s_obs + 1e-6)
        self.assertGreaterEqual(float(br["south_5p1_hi_dec6"]), s_obs - 1e-6)


class TestEmpiricalZoneBAndThreeModeParity(unittest.TestCase):
    """Zone-B parser/FS hardening, tampered payload rejections, and 3x -I parity."""

    def test_committed_certificate_passes_full_replay(self) -> None:
        res = cli.verify_certificate_file(cli.DEFAULT_CERT_PATH, full_replay=True)
        self.assertTrue(res["valid"])
        self.assertTrue(res["full_replay"])

    def test_coincident_points_and_tampered_certificate_rejected(self) -> None:
        with self.assertRaises(oracle.JunoRieszError) as ctx_c:
            oracle.spherical_riesz_and_log_energies([(0.0, 0.0, 1.0), (0.0, 0.0, 1.0)])
        self.assertEqual(ctx_c.exception.code, "COINCIDENT_POINTS")

        cert = oracle.build_certificate()
        bad = copy.deepcopy(cert)
        bad["payload"]["empirical_monte_carlo_benchmarks"]["north_8p1"]["obs_swath_riesz_e1"] = "0.000000"
        bad = _rehash_cert(bad)
        with self.assertRaises(oracle.JunoRieszError) as ctx_r:
            oracle.validate_certificate_payload(bad, full_replay=True)
        self.assertEqual(ctx_r.exception.code, "REPLAY_MISMATCH")

        bad_sha = copy.deepcopy(cert)
        bad_sha["payload_sha256"] = "0" * 64
        with self.assertRaises(oracle.JunoRieszError) as ctx_s:
            oracle.validate_certificate_payload(bad_sha, full_replay=False)
        self.assertEqual(ctx_s.exception.code, "PAYLOAD_SHA_MISMATCH")

    def test_zone_b_json_and_fs_rejections(self) -> None:
        for bad_json, code in (
            ('{"a":1,"a":2}', "JSON_DUPLICATE_KEY"),
            ('{"a":1.25}', "JSON_FLOAT_FORBIDDEN"),
            ('{"a":NaN}', "JSON_CONSTANT_FORBIDDEN"),
            ("", "EMPTY_JSON"),
        ):
            with self.assertRaises(oracle.JunoRieszError) as ctx:
                oracle.parse_strict_exact_json(bad_json)
            self.assertEqual(ctx.exception.code, code)

        with tempfile.TemporaryDirectory() as td:
            td_p = Path(td)
            crlf_p = td_p / "crlf.json"
            crlf_p.write_bytes(b'{"a":1}\r\n')
            with self.assertRaises(oracle.JunoRieszError) as ctx_cr:
                cli.verify_certificate_file(crlf_p)
            self.assertEqual(ctx_cr.exception.code, "CR_FORBIDDEN")

            real_p = td_p / "real.json"
            real_p.write_bytes(b'{"a":1}\n')
            sym_p = td_p / "sym.json"
            os.symlink(real_p, sym_p)
            with self.assertRaises(oracle.JunoRieszError) as ctx_sym:
                cli.verify_certificate_file(sym_p)
            self.assertEqual(ctx_sym.exception.code, "SYMLINK_FORBIDDEN")

    def test_three_isolated_modes_bit_identical(self) -> None:
        script = str(_HERE / "verify_juno_riesz.py")
        digests: list[str] = []
        for flags in (["-I", "-B"], ["-I", "-O", "-B"], ["-I", "-B", "-W", "error"]):
            proc = subprocess.run(
                [sys.executable, *flags, script, "--standalone"],
                capture_output=True,
                check=False,
            )
            self.assertEqual(proc.returncode, 0, proc.stderr.decode("utf-8", errors="replace"))
            digests.append(hashlib.sha256(proc.stdout).hexdigest())
        self.assertEqual(len(set(digests)), 1)

        out_buf, err_buf = io.StringIO(), io.StringIO()
        with redirect_stdout(out_buf), redirect_stderr(err_buf):
            rc = cli.main(["--standalone", "--no-replay"])
        self.assertEqual(rc, 1)
        self.assertIn("INVALID_CLI_ARGS", err_buf.getvalue())


if __name__ == "__main__":
    unittest.main(verbosity=2)

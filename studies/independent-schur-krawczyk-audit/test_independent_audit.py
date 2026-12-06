#!/usr/bin/env python3
"""Unit and tamper-rejection tests for verify_point_charges_independent.py (0 bare asserts)."""
from __future__ import annotations

import ast
import copy
import json
from pathlib import Path
import sys
import tempfile
import unittest

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import schur_cayley_certifier as scc
import verify_point_charges_independent as vpi


class TestIndependentPointChargesAudit(unittest.TestCase):
    def _check(self, cond: bool, msg: str) -> None:
        if not cond:
            self.fail(msg)

    def test_zero_bare_asserts_and_zero_floats_in_certifier(self) -> None:
        for fname in ("schur_cayley_certifier.py", "verify_point_charges_independent.py", "test_independent_audit.py"):
            src = (HERE / fname).read_text(encoding="utf-8")
            tree = ast.parse(src, filename=fname)
            for node in ast.walk(tree):
                if isinstance(node, ast.Assert):
                    self.fail(f"Bare assert in {fname}:{node.lineno}")
                if fname == "schur_cayley_certifier.py":
                    if isinstance(node, ast.Constant) and isinstance(node.value, float):
                        self.fail(f"Float literal in {fname}:{node.lineno}")

    def test_live_127_equilibria_exact_q_deterministic(self) -> None:
        r1 = vpi.run_audit(vpi.DEFAULT_CERT)
        r2 = vpi.run_audit(vpi.DEFAULT_CERT)
        self._check(r1["receipt_sha256"] == r2["receipt_sha256"], "Non-deterministic receipt SHA-256")
        self._check(r1["payload"]["total_equilibria_certified"] == 127, "Expected 127 total equilibria")
        n8 = r1["payload"]["configurations"]["n8-abk-milnor8-flat"]["exact_q_384bit"]
        self._check(n8["n_certified"] == 51 and n8["exceeds_maxwell"] is True, "n=8 failed 51 > 49")
        self._check(n8["morse_counts"] == [0, 22, 29, 0], f"Wrong n=8 Morse counts: {n8['morse_counts']}")

    def test_tamper_shifted_box_rejected(self) -> None:
        doc = json.loads(vpi.DEFAULT_CERT.read_text(encoding="utf-8"))
        tampered = copy.deepcopy(doc)
        # Shift first n=8 box center by 1/1000 so K(X) cannot contract inside X
        tampered["payload"]["configurations"]["n8-abk-milnor8-flat"]["boxes"][0]["center"][0] = "1/2"
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "bad.json"
            p.write_text(json.dumps(tampered), encoding="utf-8")
            with self.assertRaises(scc.CertificationError):
                vpi.run_audit(p)

    def test_tamper_duplicate_box_rejected(self) -> None:
        doc = json.loads(vpi.DEFAULT_CERT.read_text(encoding="utf-8"))
        tampered = copy.deepcopy(doc)
        boxes = tampered["payload"]["configurations"]["n6-abk-milnor8-flat"]["boxes"]
        boxes[1] = copy.deepcopy(boxes[0])
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "dup.json"
            p.write_text(json.dumps(tampered), encoding="utf-8")
            with self.assertRaises(scc.CertificationError):
                vpi.run_audit(p)


if __name__ == "__main__":
    suite = unittest.defaultTestLoader.loadTestsFromTestCase(TestIndependentPointChargesAudit)
    runner = unittest.TextTestRunner(verbosity=2)
    result = runner.run(suite)
    raise SystemExit(0 if result.wasSuccessful() else 1)

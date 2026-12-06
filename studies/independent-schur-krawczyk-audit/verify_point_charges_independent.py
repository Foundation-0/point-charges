#!/usr/bin/env python3
"""Zero-shared-code independent verifier for Foundation-0/point-charges n=2,6,7,8.

Verifies all 127 equilibria in studies/audit121dr2-pure-q-krawczyk-n6-n7-n8/
point_charges_n7_n8_certificate.json (including n=8 -> 51 > 49) without sharing
code with point_charges_n7_n8_oracle.py or verify_arb.py:

  - Default engine: pure stdlib exact-Q 384-bit outward-rounded interval Krawczyk
    + fresh midpoint preconditioner Y = H(c)^{-1} + exact Schur-Haynsworth-Sylvester
    inertia (schur_cayley_certifier.py, zero floats, zero bare asserts).
  - Optional --with-flint: independent third-party python-flint Arb ball (384-bit)
    Krawczyk + determinant non-degeneracy cross-check.
  - Optional --with-mpmath: independent third-party mpmath.iv (120-digit)
    Krawczyk + Morse index cross-check.
"""
from __future__ import annotations

import argparse
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import sys
from typing import Any

HERE = Path(__file__).resolve().parent
if str(HERE) not in sys.path:
    sys.path.insert(0, str(HERE))

import schur_cayley_certifier as scc

DEFAULT_CERT = (
    HERE.parent
    / "audit121dr2-pure-q-krawczyk-n6-n7-n8"
    / "point_charges_n7_n8_certificate.json"
)


def _cross_check_flint(cfg: dict[str, Any], prec_bits: int = 384) -> dict[str, Any]:
    """Independent third-party python-flint Arb ball verification."""
    from flint import arb, ctx, fmpq  # type: ignore

    ctx.prec = prec_bits

    def to_arb(s: Any) -> Any:
        f = Fraction(s)
        return arb(fmpq(f.numerator, f.denominator))

    sites = [[to_arb(x) for x in pt] for pt in cfg["sites"]]
    charges = [to_arb(q) for q in cfg["charges"]]

    def sq_arb(x: Any) -> Any:
        lo, hi = x.lower(), x.upper()
        out = (lo * lo).union(hi * hi)
        if x.contains(0):
            out = out.union(arb(0))
        return out

    def eval_gh(X: list[Any]) -> tuple[list[Any], list[list[Any]]]:
        g = [arb(0), arb(0), arb(0)]
        H = [[arb(0), arb(0), arb(0)] for _ in range(3)]
        for a_pt, q in zip(sites, charges):
            d = [X[k] - a_pt[k] for k in range(3)]
            s = [sq_arb(dk) for dk in d]
            r2 = s[0] + s[1] + s[2]
            scc._require(bool(r2 > 0), "flint.arb: box intersects charge site")
            r = r2.sqrt()
            q_r3 = q / (r2 * r)
            q_r5 = q / (r2 * r2 * r)
            for a in range(3):
                g[a] -= q_r3 * d[a]
                for b in range(3):
                    if a == b:
                        o1, o2 = (c for c in range(3) if c != a)
                        H[a][a] += q_r5 * (2 * s[a] - s[o1] - s[o2])
                    else:
                        H[a][b] += q_r5 * 3 * d[a] * d[b]
        return g, H

    passed = 0
    for idx, box in enumerate(cfg["boxes"]):
        c_arbs = [to_arb(x) for x in box["center"]]
        hw_arb = to_arb(box["half_width"])
        X = [arb(c_arbs[k].mid(), hw_arb.upper() + c_arbs[k].rad()) for k in range(3)]
        g_c, H_c = eval_gh(c_arbs)
        # Fresh midpoint matrix in arb_mat (exact midpoints, 384-bit)
        Hm = [[arb(H_c[a][b].mid()) for b in range(3)] for a in range(3)]
        det_m = (
            Hm[0][0] * (Hm[1][1] * Hm[2][2] - Hm[1][2] * Hm[2][1])
            - Hm[0][1] * (Hm[1][0] * Hm[2][2] - Hm[1][2] * Hm[2][0])
            + Hm[0][2] * (Hm[1][0] * Hm[2][1] - Hm[1][1] * Hm[2][0])
        )
        scc._require(not det_m.contains(0), f"flint.arb box {idx}: singular midpoint Hessian")
        Y = [
            [
                (Hm[1][1] * Hm[2][2] - Hm[1][2] * Hm[2][1]) / det_m,
                (Hm[0][2] * Hm[2][1] - Hm[0][1] * Hm[2][2]) / det_m,
                (Hm[0][1] * Hm[1][2] - Hm[0][2] * Hm[1][1]) / det_m,
            ],
            [
                (Hm[1][2] * Hm[2][0] - Hm[1][0] * Hm[2][2]) / det_m,
                (Hm[0][0] * Hm[2][2] - Hm[0][2] * Hm[2][0]) / det_m,
                (Hm[0][2] * Hm[1][0] - Hm[0][0] * Hm[1][2]) / det_m,
            ],
            [
                (Hm[1][0] * Hm[2][1] - Hm[1][1] * Hm[2][0]) / det_m,
                (Hm[0][1] * Hm[2][0] - Hm[0][0] * Hm[2][1]) / det_m,
                (Hm[0][0] * Hm[1][1] - Hm[0][1] * Hm[1][0]) / det_m,
            ],
        ]
        _, H_box = eval_gh(X)
        tr_b = H_box[0][0] + H_box[1][1] + H_box[2][2]
        scc._require(bool(tr_b.contains(0)), f"flint.arb box {idx}: harmonic trace failed")
        det_b = (
            H_box[0][0] * (H_box[1][1] * H_box[2][2] - H_box[1][2] * H_box[2][1])
            - H_box[0][1] * (H_box[1][0] * H_box[2][2] - H_box[1][2] * H_box[2][0])
            + H_box[0][2] * (H_box[1][0] * H_box[2][1] - H_box[1][1] * H_box[2][0])
        )
        scc._require(not det_b.contains(0), f"flint.arb box {idx}: det(H(X)) contains 0")

        M_k = [[arb(0)] * 3 for _ in range(3)]
        rho = arb(0)
        for a in range(3):
            rsum = arb(0)
            for b in range(3):
                acc = arb(0)
                for t in range(3):
                    acc += Y[a][t] * H_box[t][b]
                M_k[a][b] = (arb(1) if a == b else arb(0)) - acc
                rsum += abs(M_k[a][b])
            if rsum.upper() > rho.upper():
                rho = rsum
        scc._require(bool(rho < 1), f"flint.arb box {idx}: Krawczyk rho >= 1")

        dx_b = arb(0, hw_arb.upper())
        for a in range(3):
            yg = sum((Y[a][b] * g_c[b] for b in range(3)), arb(0))
            mx = sum((M_k[a][b] * dx_b for b in range(3)), arb(0))
            ka = c_arbs[a] - yg + mx
            scc._require(
                bool(X[a].lower() < ka.lower() and ka.upper() < X[a].upper()),
                f"flint.arb box {idx} axis {a}: K(X) not strictly inside X",
            )
        passed += 1

    return {
        "engine": f"python-flint.arb (prec={prec_bits})",
        "boxes_passed": passed,
        "boxes_total": len(cfg["boxes"]),
        "verified": passed == len(cfg["boxes"]),
    }


def _cross_check_mpmath(cfg: dict[str, Any], dps: int = 120) -> dict[str, Any]:
    """Independent third-party mpmath.iv interval verification."""
    from mpmath import iv, mp  # type: ignore

    iv.dps = dps
    mp.dps = dps
    sites = [
        tuple(iv.mpf(Fraction(x).numerator) / iv.mpf(Fraction(x).denominator) for x in s)
        for s in cfg["sites"]
    ]
    charges = [
        iv.mpf(Fraction(q).numerator) / iv.mpf(Fraction(q).denominator)
        for q in cfg["charges"]
    ]

    def eval_gh(bx: tuple[Any, Any, Any]) -> tuple[list[Any], list[list[Any]]]:
        z = iv.mpf(0)
        g = [z, z, z]
        H = [[z, z, z], [z, z, z], [z, z, z]]
        for (ax, ay, az), q in zip(sites, charges):
            dx, dy, dz = bx[0] - ax, bx[1] - ay, bx[2] - az
            d = (dx, dy, dz)
            r2 = dx * dx + dy * dy + dz * dz
            scc._require(bool(r2.a > 0), "mpmath.iv: box intersects charge site")
            r = iv.sqrt(r2)
            q_r3 = q / (r2 * r)
            q_r5 = q / (r2 * r2 * r)
            for a in range(3):
                g[a] -= q_r3 * d[a]
                for b in range(3):
                    if a == b:
                        o1, o2 = (c for c in range(3) if c != a)
                        H[a][a] += q_r5 * (2 * d[a] * d[a] - d[o1] * d[o1] - d[o2] * d[o2])
                    else:
                        H[a][b] += q_r5 * 3 * d[a] * d[b]
        return g, H

    passed = 0
    morse = [0, 0, 0, 0]
    for idx, box in enumerate(cfg["boxes"]):
        c_iv = tuple(iv.mpf(Fraction(x).numerator) / iv.mpf(Fraction(x).denominator) for x in box["center"])
        hw_f = Fraction(box["half_width"])
        hw_iv = iv.mpf(hw_f.numerator) / iv.mpf(hw_f.denominator)
        bx = tuple(iv.mpf([c_iv[a].a - hw_iv.b, c_iv[a].b + hw_iv.b]) for a in range(3))
        g_c, H_c = eval_gh(c_iv)
        Hm = mp.matrix([[H_c[a][b].mid for b in range(3)] for a in range(3)])
        Ym = Hm ** -1
        Y_iv = [[iv.mpf(Ym[a, b]) for b in range(3)] for a in range(3)]
        _, H_box = eval_gh(bx)
        tr_b = H_box[0][0] + H_box[1][1] + H_box[2][2]
        scc._require(bool(tr_b.a <= 0 <= tr_b.b), f"mpmath.iv box {idx}: harmonic trace failed")
        det_b = (
            H_box[0][0] * (H_box[1][1] * H_box[2][2] - H_box[1][2] * H_box[2][1])
            - H_box[0][1] * (H_box[1][0] * H_box[2][2] - H_box[1][2] * H_box[2][0])
            + H_box[0][2] * (H_box[1][0] * H_box[2][1] - H_box[1][1] * H_box[2][0])
        )
        scc._require(not (det_b.a <= 0 <= det_b.b), f"mpmath.iv box {idx}: det(H(X)) contains 0")
        M_k = [[iv.mpf(0)] * 3 for _ in range(3)]
        rho = iv.mpf(0)
        for a in range(3):
            rsum = iv.mpf(0)
            for b in range(3):
                acc = sum((Y_iv[a][t] * H_box[t][b] for t in range(3)), iv.mpf(0))
                M_k[a][b] = (iv.mpf(1) if a == b else iv.mpf(0)) - acc
                rsum += abs(M_k[a][b])
            if rsum.b > rho.b:
                rho = rsum
        scc._require(bool(rho.b < 1), f"mpmath.iv box {idx}: Krawczyk rho >= 1")
        dx_b = iv.mpf([-hw_iv.b, hw_iv.b])
        for a in range(3):
            yg = sum((Y_iv[a][b] * g_c[b] for b in range(3)), iv.mpf(0))
            mx = sum((M_k[a][b] * dx_b for b in range(3)), iv.mpf(0))
            ka = c_iv[a] - yg + mx
            scc._require(bool(bx[a].a < ka.a and ka.b < bx[a].b), f"mpmath.iv box {idx} axis {a}: K(X) not inside X")
        eigs = mp.eigsy(Hm, eigvals_only=True)
        morse[sum(1 for e in eigs if e < 0)] += 1
        passed += 1

    return {
        "engine": f"mpmath.iv (dps={dps})",
        "boxes_passed": passed,
        "boxes_total": len(cfg["boxes"]),
        "morse_counts": morse,
        "verified": passed == len(cfg["boxes"]),
    }


def run_audit(
    cert_path: Path,
    with_flint: bool = False,
    with_mpmath: bool = False,
    prec_bits: int = 384,
) -> dict[str, Any]:
    raw = cert_path.read_bytes()
    src_sha = hashlib.sha256(raw).hexdigest()
    doc = json.loads(raw.decode("utf-8"))
    configs = doc["payload"]["configurations"]
    results: dict[str, Any] = {}
    total_eq = 0
    for name in sorted(configs.keys()):
        cfg = configs[name]
        boxes_raw = [(b["center"], b["half_width"]) for b in cfg["boxes"]]
        r_q = scc.certify_point_charges_configuration(
            sites_raw=cfg["sites"],
            charges_raw=cfg["charges"],
            boxes_raw=boxes_raw,
            prec_bits=prec_bits,
        )
        scc._require(r_q["morse_counts"] == cfg["morse_counts"], f"{name}: Morse count mismatch")
        entry: dict[str, Any] = {
            "exact_q_384bit": r_q,
        }
        if with_flint:
            entry["python_flint_arb"] = _cross_check_flint(cfg, prec_bits=prec_bits)
        if with_mpmath:
            r_mp = _cross_check_mpmath(cfg, dps=120)
            scc._require(r_mp["morse_counts"] == r_q["morse_counts"], f"{name}: mpmath Morse mismatch")
            entry["mpmath_iv"] = r_mp
        results[name] = entry
        total_eq += r_q["n_certified"]

    payload = {
        "schema": "point_charges.independent_schur_krawczyk_audit.v1",
        "source_certificate_sha256": src_sha,
        "total_equilibria_certified": total_eq,
        "engines": ["exact_q_384bit"]
        + (["python_flint_arb"] if with_flint else [])
        + (["mpmath_iv"] if with_mpmath else []),
        "configurations": results,
        "all_verified": True,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return {
        "receipt_sha256": hashlib.sha256(canon).hexdigest(),
        "payload": payload,
    }


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description="Independent point-charges n=2,6,7,8 Krawczyk-Schur audit")
    parser.add_argument("--cert", default=str(DEFAULT_CERT), help="Path to point_charges_n7_n8_certificate.json")
    parser.add_argument("--with-flint", action="store_true", help="Cross-check with python-flint Arb balls")
    parser.add_argument("--with-mpmath", action="store_true", help="Cross-check with mpmath.iv")
    parser.add_argument("--json", action="store_true", help="Emit canonical JSON receipt")
    parser.add_argument("--write-receipt", default="", help="Optional path to save receipt JSON")
    args = parser.parse_args(argv)

    res = run_audit(Path(args.cert), with_flint=args.with_flint, with_mpmath=args.with_mpmath)
    if args.write_receipt:
        Path(args.write_receipt).write_text(json.dumps(res, sort_keys=True, indent=2) + "\n", encoding="utf-8")
    if args.json:
        print(json.dumps(res, sort_keys=True, indent=2))
    else:
        n8 = res["payload"]["configurations"]["n8-abk-milnor8-flat"]["exact_q_384bit"]
        print(
            f"INDEPENDENT_POINT_CHARGES_AUDIT PASS total={res['payload']['total_equilibria_certified']} "
            f"n8={n8['n_certified']}>{n8['maxwell_bound']} morse={n8['morse_counts']} "
            f"engines={','.join(res['payload']['engines'])} sha256={res['receipt_sha256']}"
        )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

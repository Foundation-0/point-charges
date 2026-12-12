#!/usr/bin/env python3
"""Zero-Shared-Code Independent Verifier & 22-Mutant Adversarial Suite for
`studies/charge-insertion-thomson-stability-lean`.

Imports nothing from `verify_charge_insertion_thomson.py`. Uses orthogonal
algebraic models:
  - 2x2 companion matrices [[a, D*b], [b, a]] over Fraction for Q(sqrt(3)),
    Q(sqrt(2)), and Q(i) (D in {3, 2, -1});
  - Direct orthonormal tangent-frame evaluation of the Riemannian spherical
    Laplace-Beltrami operator on S^d (without ambient projection matrices);
  - Symbolic multivariate polynomial differentiation for 3D harmonicity of Z_4;
  - Independent integer-square inequality checks for rational 1/sqrt(r^2) brackets;
  - 22 adversarial certificate mutations (requiring 22/22 killed);
  - Static Python AST checks (zero floats, zero bare asserts) and Pure-Init
    Lean 4.36.0 literal `[]`-axiom manifest verification.
"""

from __future__ import annotations

import ast
import copy
from fractions import Fraction
import hashlib
import json
from pathlib import Path
import re
import subprocess
import sys
from typing import Any


class IndependentAuditError(RuntimeError):
    """Raised whenever an independent invariant or mutant check fails."""


def check(cond: bool, msg: str) -> None:
    if not cond:
        raise IndependentAuditError(msg)


def reject_float_token(tok: str) -> None:
    raise IndependentAuditError(f"IEEE-754 float forbidden in exact certificate: {tok!r}")


Mat2 = tuple[tuple[Fraction, Fraction], tuple[Fraction, Fraction]]


def qmat_embed(a: Fraction, b: Fraction, disc: int) -> Mat2:
    """Represent a + b * sqrt(disc) as the 2x2 rational matrix [[a, disc*b], [b, a]]."""
    return ((a, Fraction(disc) * b), (b, a))


def qmat_add(m1: Mat2, m2: Mat2) -> Mat2:
    return (
        (m1[0][0] + m2[0][0], m1[0][1] + m2[0][1]),
        (m1[1][0] + m2[1][0], m1[1][1] + m2[1][1]),
    )


def qmat_sub(m1: Mat2, m2: Mat2) -> Mat2:
    return (
        (m1[0][0] - m2[0][0], m1[0][1] - m2[0][1]),
        (m1[1][0] - m2[1][0], m1[1][1] - m2[1][1]),
    )


def qmat_mul(m1: Mat2, m2: Mat2) -> Mat2:
    return (
        (
            m1[0][0] * m2[0][0] + m1[0][1] * m2[1][0],
            m1[0][0] * m2[0][1] + m1[0][1] * m2[1][1],
        ),
        (
            m1[1][0] * m2[0][0] + m1[1][1] * m2[1][0],
            m1[1][0] * m2[0][1] + m1[1][1] * m2[1][1],
        ),
    )


def qmat_scale(c: Fraction, m: Mat2) -> Mat2:
    return ((c * m[0][0], c * m[0][1]), (c * m[1][0], c * m[1][1]))


def qmat_inv(m: Mat2) -> Mat2:
    det = m[0][0] * m[1][1] - m[0][1] * m[1][0]
    check(det != 0, "Singular 2x2 quadratic-field matrix")
    return ((m[1][1] / det, -m[0][1] / det), (-m[1][0] / det, m[0][0] / det))


def qmat_to_scalar(m: Mat2) -> Fraction:
    """Extract pure rational value when the radical component vanishes."""
    check(m[0][0] == m[1][1] and m[0][1] == 0 and m[1][0] == 0, f"Non-rational matrix: {m}")
    return m[0][0]


def poly3_diff(poly: dict[tuple[int, int, int], int], axis: int) -> dict[tuple[int, int, int], int]:
    out: dict[tuple[int, int, int], int] = {}
    for exps, coeff in poly.items():
        power = exps[axis]
        if power > 0 and coeff != 0:
            nxt = list(exps)
            nxt[axis] -= 1
            key = (nxt[0], nxt[1], nxt[2])
            out[key] = out.get(key, 0) + coeff * power
    return {k: v for k, v in out.items() if v != 0}


def verify_orthonormal_frame_beltrami() -> None:
    """Independently verify Laplace-Beltrami trace on S^d via an explicit
    d-vector orthonormal tangent frame at rational Pythagorean points.
    """
    for d in range(1, 7):
        a = [Fraction(1)] + [Fraction(0)] * d
        for p, q in ((1, 2), (2, 3), (3, 4), (1, 3)):
            c_th = Fraction(q * q - p * p, q * q + p * p)
            s_th = Fraction(2 * p * q, q * q + p * p)
            x = [c_th, s_th] + [Fraction(0)] * (d - 1)
            check(sum(v * v for v in x) == 1, "Frame point off unit sphere")
            # Orthonormal basis of T_x S^d: t_0 = (-s_th, c_th, 0, ...) and t_m = e_{m+1}
            frame: list[list[Fraction]] = [[-s_th, c_th] + [Fraction(0)] * (d - 1)]
            for m in range(1, d):
                vec = [Fraction(0)] * (d + 1)
                vec[m + 1] = Fraction(1)
                frame.append(vec)
            for idx_u, u in enumerate(frame):
                check(sum(u[k] * x[k] for k in range(d + 1)) == 0, "Frame vector not tangent")
                for idx_v, v in enumerate(frame):
                    dot_uv = sum(u[k] * v[k] for k in range(d + 1))
                    check(dot_uv == (1 if idx_u == idx_v else 0), "Frame not orthonormal")

            diff = [x[k] - a[k] for k in range(d + 1)]
            r2 = sum(c * c for c in diff)
            for s in range(1, 6):
                # Multiply by r^{s+4} to keep all quantities exact rationals:
                frame_sum = Fraction(0)
                for u in frame:
                    u_dot_diff = sum(u[k] * diff[k] for k in range(d + 1))
                    u_norm2 = sum(u[k] * u[k] for k in range(d + 1))
                    frame_sum += Fraction(s) * (Fraction(s + 2) * u_dot_diff * u_dot_diff - r2 * u_norm2)
                x_dot_diff = sum(x[k] * diff[k] for k in range(d + 1))
                beltrami_scaled = frame_sum - Fraction(d) * r2 * (-Fraction(s) * x_dot_diff)
                expected = Fraction(s, 4) * r2 * ((s + 2 - d) * (4 - r2) + d * r2)
                check(beltrami_scaled == expected, f"Orthonormal-frame Beltrami mismatch at d={d}, s={s}")


def validate_certificate(cert: dict[str, Any]) -> None:
    check(cert.get("study") == "charge-insertion-thomson-stability-lean", "Unexpected study identifier")
    raw_copy = {k: v for k, v in cert.items() if k != "certificate_sha256"}
    expected_sha = hashlib.sha256(
        json.dumps(raw_copy, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    check(cert.get("certificate_sha256") == expected_sha, "Certificate SHA-256 mismatch")

    ci = cert["charge_insertion"]
    # 1. Anisotropic insertion witness
    aw = ci["anisotropic_witness"]
    k1, k2, k3 = (Fraction(v) for v in aw["k"])
    kappa = Fraction(aw["kappa"])
    check(k1 + k2 + k3 == 0, "Anisotropic K trace must vanish")
    check(k1 > k2 > 0 > k3 and kappa > 0, "Anisotropic K signature/kappa invalid")
    check(aw["count_jump"] == 3, "Anisotropic count jump must equal 3")
    eqs = aw["equilibria"]
    check(len(eqs) == 4, "Anisotropic witness must have 4 equilibria")
    seen_pts: set[tuple[Fraction, Fraction, Fraction]] = set()
    idx_counts = {1: 0, 2: 0}
    for item in eqs:
        px, py, pz = (Fraction(c) for c in item["point"])
        seen_pts.add((px, py, pz))
        check(pz == 0 and (px == 0) ^ (py == 0), "Equilibrium must lie strictly on e1 or e2")
        r_len = abs(px) + abs(py)
        rho = r_len * r_len * r_len
        check((rho * k1 - kappa) * px == 0 and (rho * k2 - kappa) * py == 0, "Cleared gradient non-zero")
        hx, hy, hz = (Fraction(c) for c in item["hessian_diag"])
        if px != 0:
            exp_h = (3 * k1, k2 - k1, k3 - k1)
        else:
            exp_h = (k1 - k2, 3 * k2, k3 - k2)
        check((hx, hy, hz) == exp_h, "Anisotropic Hessian formula mismatch")
        check(hx + hy + hz == 0, "Anisotropic Hessian not harmonic")
        det_val = Fraction(item["det"])
        check(det_val == hx * hy * hz and det_val != 0, "Anisotropic Hessian determinant mismatch")
        m_idx = int(item["morse_index"])
        check(m_idx == sum(1 for h in exp_h if h < 0), "Anisotropic Morse index mismatch")
        check((m_idx == 2 and det_val > 0) or (m_idx == 1 and det_val < 0), "Determinant sign vs Morse index mismatch")
        idx_counts[m_idx] = idx_counts.get(m_idx, 0) + 1
    check(len(seen_pts) == 4 and idx_counts == {1: 2, 2: 2}, "Anisotropic 2+2 split failed")

    # 2. Isotropic D_{3h} witness via 2x2 companion matrices over Q(sqrt(3))
    dw = ci["d3h_isotropic_witness"]
    ki1, ki2, ki3 = (Fraction(v) for v in dw["k"])
    kap_i = Fraction(dw["kappa"])
    beta = Fraction(dw["beta"])
    r0 = Fraction(dw["circle_radius"])
    check(ki1 == ki2 > 0 and ki3 == -2 * ki1 and kap_i == ki1 * (r0 ** 3) and beta > 0, "D_{3h} parameters invalid")
    check(dw["count_jump"] == 5, "D_{3h} count jump must equal 5")
    ray_coords_2x2 = {
        "ray_0_deg": (qmat_embed(Fraction(2), Fraction(0), 3), qmat_embed(Fraction(0), Fraction(0), 3)),
        "ray_120_deg": (qmat_embed(Fraction(-1), Fraction(0), 3), qmat_embed(Fraction(0), Fraction(1), 3)),
        "ray_240_deg": (qmat_embed(Fraction(-1), Fraction(0), 3), qmat_embed(Fraction(0), Fraction(-1), 3)),
        "ray_180_deg": (qmat_embed(Fraction(-2), Fraction(0), 3), qmat_embed(Fraction(0), Fraction(0), 3)),
        "ray_60_deg": (qmat_embed(Fraction(1), Fraction(0), 3), qmat_embed(Fraction(0), Fraction(1), 3)),
        "ray_300_deg": (qmat_embed(Fraction(1), Fraction(0), 3), qmat_embed(Fraction(0), Fraction(-1), 3)),
    }
    iso_eqs = dw["equilibria"]
    check(len(iso_eqs) == 6, "D_{3h} witness must have 6 equilibria")
    iso_idx = {1: 0, 2: 0}
    seen_labels: set[str] = set()
    for item in iso_eqs:
        lbl = str(item["label"])
        check(lbl in ray_coords_2x2 and lbl not in seen_labels, f"Unexpected/duplicate ray {lbl}")
        seen_labels.add(lbl)
        mx, my = ray_coords_2x2[lbl]
        mx2 = qmat_mul(mx, mx)
        my2 = qmat_mul(my, my)
        check(qmat_to_scalar(qmat_add(mx2, my2)) == r0 * r0, "D_{3h} ray off circle")
        # Compute gradient components C_{3,x} = 3*beta*(x^2 - y^2), C_{3,y} = -6*beta*x*y
        c3_x = qmat_scale(3 * beta, qmat_sub(mx2, my2))
        c3_y = qmat_scale(-6 * beta, qmat_mul(mx, my))
        d_theta = qmat_sub(qmat_mul(mx, c3_y), qmat_mul(my, c3_x))
        check(qmat_to_scalar(d_theta) == 0, "D_{3h} tangential derivative non-zero")
        # Second tangential derivative (-y d_x + x d_y)^2 C_3 = y^2 C_{xx} - 2 x y C_{xy} + x^2 C_{yy} - x C_x - y C_y
        c_xx = qmat_scale(6 * beta, mx)
        c_xy = qmat_scale(-6 * beta, my)
        c_yy = qmat_scale(-6 * beta, mx)
        term1 = qmat_mul(my2, c_xx)
        term2 = qmat_scale(Fraction(-2), qmat_mul(qmat_mul(mx, my), c_xy))
        term3 = qmat_mul(mx2, c_yy)
        d_theta2 = qmat_sub(qmat_sub(qmat_add(qmat_add(term1, term2), term3), qmat_mul(mx, c3_x)), qmat_mul(my, c3_y))
        tang_h = qmat_to_scalar(d_theta2)
        check(Fraction(item["tangential_hessian"]) == tang_h and tang_h != 0, "D_{3h} tangential Hessian mismatch")
        rad_h = Fraction(item["radial_hessian"])
        ax_h = Fraction(item["axial_hessian"])
        check(rad_h == 3 * ki1 and ax_h == -3 * ki1, "D_{3h} normal Hessian mismatch")
        m_idx = int(item["morse_index"])
        check(m_idx == sum(1 for v in (tang_h, rad_h, ax_h) if v < 0), "D_{3h} Morse index mismatch")
        iso_idx[m_idx] = iso_idx.get(m_idx, 0) + 1
    check(iso_idx == {1: 3, 2: 3}, "D_{3h} 3+3 Morse split failed")

    # 3. ABK-Insertion crossover records
    cross = ci["abk_insertion_crossover"]
    check(len(cross) == 7, "Expected 7 crossover rows (m=0..6)")
    for idx_m, row in enumerate(cross):
        check(row["m"] == idx_m, "Crossover m index mismatch")
        check(row["n_odd"] == 3 + 2 * idx_m and row["abk_odd"] == 4 + 20 * idx_m, "Odd ABK formula mismatch")
        check(row["maxwell_odd"] == (2 + 2 * idx_m) ** 2, "Odd Maxwell ceiling mismatch")
        check(row["surplus_odd"] == 4 * idx_m * (3 - idx_m) == row["abk_odd"] - row["maxwell_odd"], "Odd surplus mismatch")
        check(row["n_even"] == 4 + 2 * idx_m and row["insertion_even"] == 9 + 20 * idx_m, "Even insertion formula mismatch")
        check(row["maxwell_even"] == (3 + 2 * idx_m) ** 2, "Even Maxwell ceiling mismatch")
        check(row["surplus_even"] == 4 * idx_m * (2 - idx_m) == row["insertion_even"] - row["maxwell_even"], "Even surplus mismatch")

    # 4. Zonal quartic symbolic harmonicity & 2x2 Q(i) isotropic locus
    check(ci["zonal_quartic_harmonic_and_isotropic_vanishing"] is True, "Zonal quartic flag must be True")
    z4_poly = {(4, 0, 0): 3, (2, 2, 0): 6, (0, 4, 0): 3, (2, 0, 2): -24, (0, 2, 2): -24, (0, 0, 4): 8}
    lap_z4: dict[tuple[int, int, int], int] = {}
    for ax in range(3):
        d2 = poly3_diff(poly3_diff(z4_poly, ax), ax)
        for k, v in d2.items():
            lap_z4[k] = lap_z4.get(k, 0) + v
    check(all(v == 0 for v in lap_z4.values()), "Symbolic 3D Laplacian of Z_4 non-zero")
    j_mat = qmat_embed(Fraction(0), Fraction(1), -1)
    for a_re in (-2, 1, 3):
        for b_im in (-1, 2):
            u_mat = qmat_embed(Fraction(a_re), Fraction(b_im), -1)
            for sgn in (Fraction(1), Fraction(-1)):
                y_mat = qmat_mul(qmat_scale(sgn, j_mat), u_mat)
                rho2_mat = qmat_add(qmat_mul(u_mat, u_mat), qmat_mul(y_mat, y_mat))
                check(qmat_to_scalar(rho2_mat) == 0, "2x2 Q(i) isotropic ray norm non-zero")

    # 5. Spherical Riesz-Beltrami & Thomson N=8
    sr = cert["spherical_riesz_and_thomson_n8"]
    check(sr["beltrami_trace_checks"] == 30, "Expected 30 (d, s) Beltrami trace checks")
    s4 = sr["s4_coulomb_sign_reversal"]
    r2_n, r2_c, r2_f = Fraction(s4["r2_near"]), Fraction(s4["r2_critical"]), Fraction(s4["r2_far"])
    check(0 < r2_n < r2_c < r2_f <= 4 and r2_c == Fraction(4, 5), "S^4 chord ordering/critical root invalid")
    check(s4["trace_near"] == -4 + 5 * r2_n < 0, "S^4 near trace must be negative (< 0)")
    check(s4["trace_critical"] == -4 + 5 * r2_c == 0, "S^4 critical trace must vanish")
    check(s4["trace_far"] == -4 + 5 * r2_f > 0, "S^4 far trace must be positive (> 0)")

    cp = sr["cross_polytope_equilibria"]
    check(len(cp) == 5, "Expected 5 cross-polytope records (d=1..5)")
    for idx_d, rec in enumerate(cp, start=1):
        check(rec["d"] == idx_d and rec["N"] == 2 * (idx_d + 1), "Cross-polytope (d, N) mismatch")
        check(Fraction(rec["E2"]) == Fraction((idx_d + 1) * (4 * idx_d + 1), 4), "Cross-polytope E2 mismatch")

    th = sr["thomson_n8_cube_vs_antiprism"]
    cube_e2 = Fraction(th["cube_e2"])
    check(cube_e2 == Fraction(29, 2), "Regular cube E2 must equal 29/2")

    # Independent Q(sqrt(2)) 2x2 companion-matrix verification of D_{4d} antiprism E_2(u)
    def d4d_e2_matrix(u: Fraction) -> Fraction:
        r_adj = qmat_embed(4 - 2 * u, -u, 2)
        r_opp = qmat_embed(4 - 2 * u, u, 2)
        cross_sum = qmat_scale(Fraction(8), qmat_add(qmat_inv(r_adj), qmat_inv(r_opp)))
        within_sum = Fraction(5, 1) / u
        return within_sum + qmat_to_scalar(cross_sum)

    e2_2_3 = Fraction(th["d4d_e2_at_cube_latitude_2_3"])
    e2_7_10 = Fraction(th["d4d_e2_at_u_7_10"])
    e2_9_13 = Fraction(th["d4d_e2_at_u_9_13"])
    check(e2_2_3 == d4d_e2_matrix(Fraction(2, 3)) == Fraction(201, 14), "D_{4d} E2(2/3) matrix check failed")
    check(e2_7_10 == d4d_e2_matrix(Fraction(7, 10)) == Fraction(29010, 2023), "D_{4d} E2(7/10) matrix check failed")
    check(e2_9_13 == d4d_e2_matrix(Fraction(9, 13)) == Fraction(64129, 4473), "D_{4d} E2(9/13) matrix check failed")
    check(e2_9_13 < e2_7_10 < e2_2_3 < cube_e2, "D_{4d} strict E2 hierarchy broken")

    p1, c1, d1 = (int(v) for v in th["s2q_rational_antiprism_top_triple"])
    q2, c2, d2 = (int(v) for v in th["s2q_rational_antiprism_bottom_triple"])
    check(p1 * p1 + c1 * c1 == d1 * d1 and d1 > 0, "Top triple off S^2(Q)")
    check(2 * q2 * q2 + c2 * c2 == d2 * d2 and d2 > 0, "Bottom triple off S^2(Q)")
    pts_s2q = [
        (Fraction(p1, d1), Fraction(0), Fraction(c1, d1)),
        (Fraction(0), Fraction(p1, d1), Fraction(c1, d1)),
        (Fraction(-p1, d1), Fraction(0), Fraction(c1, d1)),
        (Fraction(0), Fraction(-p1, d1), Fraction(c1, d1)),
        (Fraction(q2, d2), Fraction(q2, d2), Fraction(-c2, d2)),
        (Fraction(-q2, d2), Fraction(q2, d2), Fraction(-c2, d2)),
        (Fraction(-q2, d2), Fraction(-q2, d2), Fraction(-c2, d2)),
        (Fraction(q2, d2), Fraction(-q2, d2), Fraction(-c2, d2)),
    ]
    shell_counts: dict[str, int] = {}
    e2_acc = Fraction(0)
    for i in range(8):
        for j in range(i + 1, 8):
            r2_val = sum((pts_s2q[i][k] - pts_s2q[j][k]) ** 2 for k in range(3))
            check(r2_val > 0, "Zero chord in S^2(Q) antiprism")
            e2_acc += Fraction(1, 1) / r2_val
            k_str = f"{r2_val.numerator}/{r2_val.denominator}" if r2_val.denominator != 1 else str(r2_val.numerator)
            shell_counts[k_str] = shell_counts.get(k_str, 0) + 1

    s2q_e2 = Fraction(th["s2q_rational_antiprism_e2"])
    check(s2q_e2 == e2_acc == Fraction(124337817953, 8664433920) < cube_e2, "S^2(Q) antiprism E2 mismatch")
    check(th["s2q_distinct_r2_multiplicities"] == shell_counts and sum(shell_counts.values()) == 28, "Shell multiplicities mismatch")

    scale = 1_000_000
    scale2 = scale * scale
    brackets = th["s2q_r2_brackets_1e6"]
    check(set(brackets.keys()) == set(shell_counts.keys()), "Bracket shell keys mismatch")
    e1_hi_num = 0
    for k_str, mult in shell_counts.items():
        b_rec = brackets[k_str]
        rn, rd = int(b_rec["r2_num"]), int(b_rec["r2_den"])
        check(Fraction(rn, rd) == Fraction(k_str), "Bracket r2 fraction mismatch")
        lo_i, hi_i = int(b_rec["inv_sqrt_lo_1e6"]), int(b_rec["inv_sqrt_hi_1e6"])
        check(hi_i == lo_i + 1, "Bracket width must be 1e-6")
        check(lo_i * lo_i * rn <= scale2 * rd < hi_i * hi_i * rn, f"Invalid inverse-sqrt bracket at {k_str}")
        e1_hi_num += mult * hi_i

    lo_edge = int(th["cube_edge_inv_sqrt_lo_1e6"])
    lo_face = int(th["cube_face_inv_sqrt_lo_1e6"])
    check(lo_edge * lo_edge * 4 <= scale2 * 3 < (lo_edge + 1) * (lo_edge + 1) * 4, "Cube edge lower bracket invalid")
    check(lo_face * lo_face * 8 <= scale2 * 3 < (lo_face + 1) * (lo_face + 1) * 8, "Cube face lower bracket invalid")
    cube_lo_num = 12 * lo_edge + 12 * lo_face + 4 * 500_000

    s2q_e1_hi = Fraction(th["s2q_e1_upper_1e6"])
    cube_e1_lo = Fraction(th["cube_e1_lower_1e6"])
    margin = Fraction(th["e1_strict_dominance_margin_1e6"])
    check(s2q_e1_hi == Fraction(e1_hi_num, scale), "S^2(Q) E1 upper sum mismatch")
    check(cube_e1_lo == Fraction(cube_lo_num, scale), "Cube E1 lower sum mismatch")
    check(margin == cube_e1_lo - s2q_e1_hi and margin > 0, "Strict E1 dominance failed")


def rehash_mutant(m: dict[str, Any]) -> dict[str, Any]:
    raw = {k: v for k, v in m.items() if k != "certificate_sha256"}
    m["certificate_sha256"] = hashlib.sha256(
        json.dumps(raw, sort_keys=True, separators=(",", ":")).encode("utf-8")
    ).hexdigest()
    return m


def run_adversarial_mutant_suite(cert: dict[str, Any]) -> dict[str, int]:
    mutants: list[tuple[str, Any]] = []

    def add_mut(name: str, fn: Any, rehash: bool = True) -> None:
        mc = copy.deepcopy(cert)
        fn(mc)
        if rehash:
            rehash_mutant(mc)
        mutants.append((name, mc))

    add_mut("M01_sha256_tamper", lambda c: c.__setitem__("certificate_sha256", "0" * 64), rehash=False)
    add_mut("M02_aniso_non_harmonic_k", lambda c: c["charge_insertion"]["anisotropic_witness"].__setitem__("k", ["64", "27", "-90"]))
    add_mut("M03_aniso_morse_index_swap", lambda c: c["charge_insertion"]["anisotropic_witness"]["equilibria"][0].__setitem__("morse_index", 1))
    add_mut("M04_aniso_det_tamper", lambda c: c["charge_insertion"]["anisotropic_witness"]["equilibria"][2].__setitem__("det", "353646"))
    add_mut("M05_aniso_jump_tamper", lambda c: c["charge_insertion"]["anisotropic_witness"].__setitem__("count_jump", 4))
    add_mut("M06_d3h_tangential_sign_flip", lambda c: c["charge_insertion"]["d3h_isotropic_witness"]["equilibria"][0].__setitem__("tangential_hessian", "135"))
    add_mut("M07_d3h_jump_tamper", lambda c: c["charge_insertion"]["d3h_isotropic_witness"].__setitem__("count_jump", 3))
    add_mut("M08_abk_odd_surplus_tamper", lambda c: c["charge_insertion"]["abk_insertion_crossover"][1].__setitem__("surplus_odd", 12))
    add_mut("M09_abk_even_n8_tie_break_tamper", lambda c: c["charge_insertion"]["abk_insertion_crossover"][2].__setitem__("surplus_even", 4))
    add_mut("M10_zonal_quartic_flag_false", lambda c: c["charge_insertion"].__setitem__("zonal_quartic_harmonic_and_isotropic_vanishing", False))
    add_mut("M11_beltrami_count_tamper", lambda c: c["spherical_riesz_and_thomson_n8"].__setitem__("beltrami_trace_checks", 29))
    add_mut("M12_s4_near_trace_positive_flip", lambda c: c["spherical_riesz_and_thomson_n8"]["s4_coulomb_sign_reversal"].__setitem__("trace_near", 2))
    add_mut("M13_s4_critical_chord_tamper", lambda c: c["spherical_riesz_and_thomson_n8"]["s4_coulomb_sign_reversal"].__setitem__("r2_critical", "3/5"))
    add_mut("M14_cross_polytope_e2_tamper", lambda c: c["spherical_riesz_and_thomson_n8"]["cross_polytope_equilibria"][2].__setitem__("E2", "14"))
    add_mut("M15_cube_e2_tamper", lambda c: c["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"].__setitem__("cube_e2", "15"))
    add_mut("M16_d4d_cube_lat_e2_tamper", lambda c: c["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"].__setitem__("d4d_e2_at_cube_latitude_2_3", "29/2"))
    add_mut("M17_d4d_u9_13_e2_tamper", lambda c: c["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"].__setitem__("d4d_e2_at_u_9_13", "64130/4473"))
    add_mut("M18_s2q_top_triple_off_sphere", lambda c: c["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"].__setitem__("s2q_rational_antiprism_top_triple", [44, 28, 53]))
    add_mut("M19_s2q_e2_tamper", lambda c: c["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"].__setitem__("s2q_rational_antiprism_e2", "201/14"))
    add_mut("M20_s2q_shell_mult_tamper", lambda c: c["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"]["s2q_distinct_r2_multiplicities"].__setitem__("4050/2809", 5))
    add_mut("M21_s2q_inv_sqrt_underbracket", lambda c: c["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"]["s2q_r2_brackets_1e6"]["4050/2809"].__setitem__("inv_sqrt_hi_1e6", 832814))
    add_mut("M22_cube_inv_sqrt_overbracket", lambda c: c["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"].__setitem__("cube_edge_inv_sqrt_lo_1e6", 866026))

    killed = 0
    for name, m_cert in mutants:
        try:
            validate_certificate(m_cert)
        except IndependentAuditError:
            killed += 1
        else:
            raise IndependentAuditError(f"Adversarial mutant SURVIVED: {name}")
    check(killed == len(mutants) == 22, f"Expected 22/22 mutants killed, got {killed}/{len(mutants)}")
    return {"mutants_killed": killed, "mutants_total": len(mutants)}


def strip_lean_comments_and_strings(text: str) -> str:
    out: list[str] = []
    i, n, depth = 0, len(text), 0
    in_line = False
    in_str = False
    while i < n:
        ch = text[i]
        nxt = text[i + 1] if i + 1 < n else ""
        if in_line:
            if ch == "\n":
                in_line = False
                out.append("\n")
            i += 1
            continue
        if depth > 0:
            if ch == "/" and nxt == "-":
                depth += 1
                i += 2
            elif ch == "-" and nxt == "/":
                depth -= 1
                i += 2
            else:
                if ch == "\n":
                    out.append("\n")
                i += 1
            continue
        if in_str:
            if ch == "\\" and i + 1 < n:
                i += 2
                continue
            if ch == '"':
                in_str = False
            i += 1
            continue
        if ch == "-" and nxt == "-":
            in_line = True
            i += 2
            continue
        if ch == "/" and nxt == "-":
            depth = 1
            i += 2
            continue
        if ch == '"':
            in_str = True
            out.append('""')
            i += 1
            continue
        out.append(ch)
        i += 1
    return "".join(out)


def verify_pure_init_and_ast_hygiene(study_dir: Path) -> dict[str, int]:
    for py_name in ("verify_charge_insertion_thomson.py", "test_charge_insertion_thomson_independent.py"):
        src = (study_dir / py_name).read_text(encoding="utf-8")
        tree = ast.parse(src, filename=py_name)
        for node in ast.walk(tree):
            if isinstance(node, ast.Assert):
                raise IndependentAuditError(f"Bare assert forbidden in {py_name}")
            if isinstance(node, ast.Constant) and isinstance(node.value, float):
                raise IndependentAuditError(f"Float literal forbidden in {py_name}")

    check(
        (study_dir / "lean-toolchain").read_text(encoding="utf-8").strip() == "leanprover/lean4:v4.36.0",
        "Toolchain must be leanprover/lean4:v4.36.0",
    )
    manifest = json.loads((study_dir / "lake-manifest.json").read_text(encoding="utf-8"))
    check(manifest.get("packages") == [], "lake-manifest.json packages must be []")

    lean_code = strip_lean_comments_and_strings(
        (study_dir / "ChargeInsertionThomsonStability.lean").read_text(encoding="utf-8")
    )
    forbidden = [
        r"\bsorry\b",
        r"\badmit\b",
        r"\baxiom\b",
        r"\bnative_decide\b",
        r"\bbv_decide\b",
        r"\bClassical\b",
        r"\bpropext\b",
        r"\bQuot\.sound\b",
        r"\bnoncomputable\b",
        r"\bpartial\b",
        r"\bunsafe\b",
        r"\blemma\b",
        r"\bexample\b",
        r"#eval\b",
        r"#reduce\b",
    ]
    for pat in forbidden:
        check(re.search(pat, lean_code) is None, f"Forbidden token {pat} in ChargeInsertionThomsonStability.lean")

    token_re = re.compile(
        r"(?m)^\s*(?:(?P<kind>namespace|section|end)\s+(?P<name>[A-Za-z0-9_.']+)"
        r"|(?P<priv>private\s+)?theorem\s+(?P<tname>[A-Za-z0-9_']+))"
    )
    stack: list[tuple[str, str]] = []
    pub_thms: list[str] = []
    priv_thms: list[str] = []
    for m in token_re.finditer(lean_code):
        kind = m.group("kind")
        if kind in ("namespace", "section"):
            for part in m.group("name").split("."):
                stack.append((kind, part))
        elif kind == "end":
            ename = m.group("name")
            for idx in range(len(stack) - 1, -1, -1):
                if stack[idx][1] == ename:
                    del stack[idx:]
                    break
        else:
            ns = [n for k, n in stack if k == "namespace"]
            fq = ".".join(ns + [m.group("tname")])
            if m.group("priv"):
                priv_thms.append(fq)
            else:
                pub_thms.append(fq)

    va_code = strip_lean_comments_and_strings((study_dir / "VerifyAxioms.lean").read_text(encoding="utf-8"))
    va_queries = re.findall(r"(?m)^\s*#print\s+axioms\s+([A-Za-z0-9_.']+)\s*$", va_code)
    check(va_queries == pub_thms, "VerifyAxioms.lean does not match public theorems 1-to-1")

    ax_lines = [
        ln.strip()
        for ln in (study_dir / "axioms_manifest.txt").read_text(encoding="utf-8").splitlines()
        if ln.strip()
    ]
    check(
        ax_lines == [f"'{t}' does not depend on any axioms" for t in pub_thms],
        "axioms_manifest.txt does not certify literal [] axioms for every public theorem",
    )
    return {"public_theorems": len(pub_thms), "private_theorems": len(priv_thms)}


def main() -> int:
    study_dir = Path(__file__).resolve().parent
    proc = subprocess.run(
        [sys.executable, "-I", "-B", str(study_dir / "verify_charge_insertion_thomson.py"), "--json"],
        capture_output=True,
        text=True,
        check=True,
    )
    cert = json.loads(proc.stdout, parse_float=reject_float_token)
    verify_orthonormal_frame_beltrami()
    validate_certificate(cert)
    mutant_stats = run_adversarial_mutant_suite(cert)
    hygiene_stats = verify_pure_init_and_ast_hygiene(study_dir)

    summary = {
        "status": "PASS",
        "mutants_killed": f"{mutant_stats['mutants_killed']}/{mutant_stats['mutants_total']}",
        "lean_public_theorems_zero_axioms": hygiene_stats["public_theorems"],
        "lean_private_theorems": hygiene_stats["private_theorems"],
        "certificate_sha256": cert["certificate_sha256"],
    }
    sys.stdout.write(json.dumps(summary, sort_keys=True) + "\n")
    return 0


if __name__ == "__main__":
    sys.exit(main())

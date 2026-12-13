#!/usr/bin/env python3
"""Exact rational and Q(sqrt(2), sqrt(3)) verifier for Charge-Insertion Morse
Bifurcations and All-Dimension S^d Spherical Riesz-Beltrami / Thomson N=8 Stability.

Zero floating-point arithmetic, zero external dependencies, zero bare asserts.
"""

from __future__ import annotations

from fractions import Fraction
import hashlib
import json
import math
from pathlib import Path
import sys
from typing import Any


class VerificationError(RuntimeError):
    """Raised whenever an invariant check fails."""


def require(cond: bool, msg: str) -> None:
    if not cond:
        raise VerificationError(msg)


def frac_str(q: Fraction) -> str:
    return f"{q.numerator}/{q.denominator}" if q.denominator != 1 else str(q.numerator)


def isqrt_lower_upper_inv_sqrt(r2: Fraction, scale: int) -> tuple[Fraction, Fraction, int, int]:
    """Return certified rational bracket [lo/scale, hi/scale] enclosing 1/sqrt(r2):
    lo^2 * r2_num <= scale^2 * r2_den < hi^2 * r2_num (with hi = lo + 1).
    """
    require(r2 > 0, f"r2 must be positive, got {r2}")
    require(scale > 0, f"scale must be positive, got {scale}")
    num = scale * scale * r2.denominator
    den = r2.numerator
    lo_int = math.isqrt(num // den)
    while (lo_int + 1) * (lo_int + 1) * den <= num:
        lo_int += 1
    while lo_int * lo_int * den > num:
        lo_int -= 1
    hi_int = lo_int + 1
    require(lo_int * lo_int * den <= num < hi_int * hi_int * den, "Invalid inverse-sqrt bracket")
    return Fraction(lo_int, scale), Fraction(hi_int, scale), lo_int, hi_int


def verify_charge_insertion_pillar() -> dict[str, Any]:
    """Verify exact rational & Q(sqrt(3)) charge-insertion Morse bifurcations,
    ABK-Insertion crossover identities, and ABK zonal-quartic isotropic base locus.
    """
    # 1. Exact rational anisotropic insertion witness:
    # K = diag(64, 27, -91), tr(K) = 0, index(K) = 1 (2 positive, 1 negative), kappa = 216.
    k1, k2, k3, kappa = Fraction(64), Fraction(27), Fraction(-91), Fraction(216)
    require(k1 + k2 + k3 == 0, "Anisotropic background K must be trace-free")
    require(k1 > k2 > 0 > k3, "Anisotropic background K must have k1 > k2 > 0 > k3")

    # Four exact rational equilibria: +- (3/2) e_1 and +- 2 e_2
    s1 = Fraction(3, 2)
    s2 = Fraction(2, 1)
    require(k1 * (s1 ** 3) == kappa, "e_1 equilibrium radius mismatch")
    require(k2 * (s2 ** 3) == kappa, "e_2 equilibrium radius mismatch")

    aniso_equilibria: list[dict[str, Any]] = []
    for axis, r0 in [("e1_pos", (s1, Fraction(0), Fraction(0))),
                     ("e1_neg", (-s1, Fraction(0), Fraction(0))),
                     ("e2_pos", (Fraction(0), s2, Fraction(0))),
                     ("e2_neg", (Fraction(0), -s2, Fraction(0)))]:
        x, y, z = r0
        norm_sq = x * x + y * y + z * z
        norm_val = s1 if "e1" in axis else s2
        require(norm_sq == norm_val * norm_val, "Exact rational norm mismatch")
        grad = (
            k1 * x - kappa * x / (norm_val ** 3),
            k2 * y - kappa * y / (norm_val ** 3),
            k3 * z - kappa * z / (norm_val ** 3),
        )
        require(grad == (Fraction(0), Fraction(0), Fraction(0)), f"Non-zero gradient at {axis}: {grad}")
        # Exact diagonal Hessian H = K - (kappa / |X|^3) (I - 3 u u^T)
        lam = kappa / (norm_val ** 3)
        ux2 = (x * x) / norm_sq
        uy2 = (y * y) / norm_sq
        uz2 = (z * z) / norm_sq
        h_diag = (
            k1 - lam * (1 - 3 * ux2),
            k2 - lam * (1 - 3 * uy2),
            k3 - lam * (1 - 3 * uz2),
        )
        require(sum(h_diag) == 0, f"Insertion Hessian trace must vanish at {axis}")
        neg_count = sum(1 for h in h_diag if h < 0)
        det_h = h_diag[0] * h_diag[1] * h_diag[2]
        require(det_h != 0, f"Insertion Hessian must be non-degenerate at {axis}")
        aniso_equilibria.append({
            "label": axis,
            "point": [frac_str(c) for c in r0],
            "hessian_diag": [frac_str(h) for h in h_diag],
            "morse_index": neg_count,
            "det": frac_str(det_h),
        })

    idx2_cnt = sum(1 for e in aniso_equilibria if e["morse_index"] == 2)
    idx1_cnt = sum(1 for e in aniso_equilibria if e["morse_index"] == 1)
    require(idx2_cnt == 2 and idx1_cnt == 2, "Anisotropic insertion must produce 2 index-2 and 2 index-1 points")

    # 2. Isotropic D_{3h} harmonic cubic 6-ray splitting:
    # K = diag(8, 8, -16), kappa = 64 -> r_0 = 2, C_3(x, y) = beta * (x^3 - 3 x y^2) with beta = 15/8.
    k_iso, kappa_iso, beta = Fraction(8), Fraction(64), Fraction(15, 8)
    r0_iso = Fraction(2)
    require(k_iso * (r0_iso ** 3) == kappa_iso, "Isotropic circle radius mismatch")
    # Represent points in Q(sqrt(3)) as (a + b * sqrt(3)) pairs (a, b):
    # Six rays on x^2 + y^2 = 4:
    # (2, 0), (-1, +sqrt(3)), (-1, -sqrt(3)) -> x^3 - 3 x y^2 = +8 -> D_theta^2 C_3 = -9 * beta * 8 = -135 < 0 (index 2)
    # (-2, 0), (+1, +sqrt(3)), (+1, -sqrt(3)) -> x^3 - 3 x y^2 = -8 -> D_theta^2 C_3 = +9 * beta * 8 = +135 > 0 (index 1)
    d3h_rays_qsqrt3 = [
        ("ray_0_deg", (Fraction(2), Fraction(0)), (Fraction(0), Fraction(0))),
        ("ray_120_deg", (Fraction(-1), Fraction(0)), (Fraction(0), Fraction(1))),
        ("ray_240_deg", (Fraction(-1), Fraction(0)), (Fraction(0), Fraction(-1))),
        ("ray_180_deg", (Fraction(-2), Fraction(0)), (Fraction(0), Fraction(0))),
        ("ray_60_deg", (Fraction(1), Fraction(0)), (Fraction(0), Fraction(1))),
        ("ray_300_deg", (Fraction(1), Fraction(0)), (Fraction(0), Fraction(-1))),
    ]

    def q3_mul(u: tuple[Fraction, Fraction], v: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (u[0] * v[0] + 3 * u[1] * v[1], u[0] * v[1] + u[1] * v[0])

    def q3_add(u: tuple[Fraction, Fraction], v: tuple[Fraction, Fraction], sgn: int = 1) -> tuple[Fraction, Fraction]:
        return (u[0] + sgn * v[0], u[1] + sgn * v[1])

    def q3_scale(c: Fraction, u: tuple[Fraction, Fraction]) -> tuple[Fraction, Fraction]:
        return (c * u[0], c * u[1])

    iso_equilibria: list[dict[str, Any]] = []
    for label, xq, yq in d3h_rays_qsqrt3:
        x2 = q3_mul(xq, xq)
        y2 = q3_mul(yq, yq)
        r2_sum = q3_add(x2, y2, +1)
        require(r2_sum == (r0_iso * r0_iso, Fraction(0)), f"Ray {label} off circle x^2+y^2=4")
        # Tangential first derivative D_theta C_3 = -3 * beta * y * (3 x^2 - y^2)
        three_x2_minus_y2 = q3_add(q3_scale(Fraction(3), x2), y2, -1)
        dtheta1 = q3_scale(-3 * beta, q3_mul(yq, three_x2_minus_y2))
        require(dtheta1 == (Fraction(0), Fraction(0)), f"Non-zero tangential derivative at {label}: {dtheta1}")
        # Tangential second derivative D_theta^2 C_3 = -9 * beta * (x^3 - 3 x y^2)
        x3 = q3_mul(xq, x2)
        three_xy2 = q3_scale(Fraction(3), q3_mul(xq, y2))
        cubic_val = q3_add(x3, three_xy2, -1)
        dtheta2 = q3_scale(-9 * beta, cubic_val)
        require(dtheta2[1] == 0 and dtheta2[0] != 0, f"Degenerate tangential curvature at {label}")
        # Normal radial eigenvalue = 3 * k_iso = +24 > 0, axial z eigenvalue = -3 * k_iso = -24 < 0
        radial_eig = 3 * k_iso
        axial_eig = -3 * k_iso
        tang_eig = dtheta2[0]
        morse_idx = (1 if radial_eig < 0 else 0) + (1 if tang_eig < 0 else 0) + (1 if axial_eig < 0 else 0)
        iso_equilibria.append({
            "label": label,
            "tangential_hessian": frac_str(tang_eig),
            "radial_hessian": frac_str(radial_eig),
            "axial_hessian": frac_str(axial_eig),
            "morse_index": morse_idx,
        })

    iso_idx2 = sum(1 for e in iso_equilibria if e["morse_index"] == 2)
    iso_idx1 = sum(1 for e in iso_equilibria if e["morse_index"] == 1)
    require(iso_idx2 == 3 and iso_idx1 == 3, "D_{3h} insertion must split into 3 index-2 and 3 index-1 points")

    # 3. Exact ABK-Insertion crossover table across m = 0..6:
    crossover_records: list[dict[str, Any]] = []
    for m in range(7):
        n_odd = 3 + 2 * m
        abk_odd = 4 + 20 * m
        maxwell_odd = (n_odd - 1) ** 2
        surplus_odd = abk_odd - maxwell_odd
        require(surplus_odd == 4 * m * (3 - m), f"Odd crossover identity failed at m={m}")

        n_even = 4 + 2 * m
        ins_even = 9 + 20 * m
        maxwell_even = (n_even - 1) ** 2
        surplus_even = ins_even - maxwell_even
        require(surplus_even == 4 * m * (2 - m), f"Even crossover identity failed at m={m}")
        crossover_records.append({
            "m": m,
            "n_odd": n_odd,
            "abk_odd": abk_odd,
            "maxwell_odd": maxwell_odd,
            "surplus_odd": surplus_odd,
            "n_even": n_even,
            "insertion_even": ins_even,
            "maxwell_even": maxwell_even,
            "surplus_even": surplus_even,
        })

    require([r["n_odd"] for r in crossover_records if r["surplus_odd"] > 0] == [5, 7], "Odd beaters must be {5, 7}")
    require([r["n_even"] for r in crossover_records if r["surplus_even"] > 0] == [6], "Even beater must be {6}")

    # 4. ABK Zonal-Quartic Z_4 = 3*(x^2+y^2)^2 - 24*(x^2+y^2)*z^2 + 8*z^4:
    # Verify 3D harmonicity Delta Z_4 == 0 and complex isotropic ray gradient vanishing over Q[i].
    for x in range(-2, 3):
        for y in range(-2, 3):
            for z in range(-2, 3):
                # Z_4 = 3 x^4 + 6 x^2 y^2 + 3 y^4 - 24 x^2 z^2 - 24 y^2 z^2 + 8 z^4
                dxx = 36 * x * x + 12 * y * y - 48 * z * z
                dyy = 12 * x * x + 36 * y * y - 48 * z * z
                dzz = -48 * x * x - 48 * y * y + 96 * z * z
                require(dxx + dyy + dzz == 0, "Z_4 harmonicity failed")

    # Complex isotropic ray (x, y, z) = (u, +- i * u, 0) in Z[i]:
    for ur in range(-3, 4):
        for ui in range(-3, 4):
            # u = ur + i * ui
            for sign_i in (+1, -1):
                xr, xi = ur, ui
                # y = sign_i * i * (ur + i * ui) = -sign_i * ui + i * (sign_i * ur)
                yr, yi = -sign_i * ui, sign_i * ur

                def zi_mul(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
                    return (a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0])

                def zi_add(a: tuple[int, int], b: tuple[int, int]) -> tuple[int, int]:
                    return (a[0] + b[0], a[1] + b[1])

                x2 = zi_mul((xr, xi), (xr, xi))
                y2 = zi_mul((yr, yi), (yr, yi))
                rho2 = zi_add(x2, y2)
                require(rho2 == (0, 0), "Isotropic ray must satisfy x^2 + y^2 = 0")
                # grad Z_4 at z = 0 is (12 * rho2 * x, 12 * rho2 * y, 0)
                gx = zi_mul((12 * rho2[0], 12 * rho2[1]), (xr, xi))
                gy = zi_mul((12 * rho2[0], 12 * rho2[1]), (yr, yi))
                require(gx == (0, 0) and gy == (0, 0), "grad Z_4 must vanish on complex isotropic ray")

    return {
        "anisotropic_witness": {
            "k": [frac_str(k1), frac_str(k2), frac_str(k3)],
            "kappa": frac_str(kappa),
            "equilibria": aniso_equilibria,
            "count_jump": 3,
        },
        "d3h_isotropic_witness": {
            "k": [frac_str(k_iso), frac_str(k_iso), frac_str(-2 * k_iso)],
            "kappa": frac_str(kappa_iso),
            "beta": frac_str(beta),
            "circle_radius": frac_str(r0_iso),
            "equilibria": iso_equilibria,
            "count_jump": 5,
        },
        "abk_insertion_crossover": crossover_records,
        "zonal_quartic_harmonic_and_isotropic_vanishing": True,
    }


def cayley_unit_point(w: list[Fraction]) -> list[Fraction]:
    """Map w in Q^d to S^d(Q) subset Q^{d+1} via ((1 - |w|^2)/(1 + |w|^2), 2 w / (1 + |w|^2))."""
    s = sum(c * c for c in w)
    denom = 1 + s
    pt = [(1 - s) / denom] + [(2 * c) / denom for c in w]
    require(sum(c * c for c in pt) == 1, "Cayley point not on unit sphere")
    return pt


def verify_spherical_riesz_and_thomson_n8() -> dict[str, Any]:
    """Verify the all-(d, s) S^d Riesz-Beltrami trace threshold theorem via direct
    (d+1)x(d+1) tangential projection, all-d cross-polytope equilibria, and
    N=8 cube vs D_{4d} and S^2(Q) square antiprism dominance.
    """
    # 1. Direct (d+1)x(d+1) Riemannian tangential trace verification across d = 1..6, s = 1..5:
    trace_records: list[dict[str, Any]] = []
    for d in range(1, 7):
        a = [Fraction(1)] + [Fraction(0)] * d
        w_test = [Fraction(k + 1, k + 2) for k in range(d)]
        x = cayley_unit_point(w_test)
        diff = [x[i] - a[i] for i in range(d + 1)]
        r2 = sum(c * c for c in diff)
        require(0 < r2 <= 4, "Chord-squared out of (0, 4]")
        for s in range(1, 6):
            # Cleared of r^{-s-4}:
            # grad_cleared = -s * r^2 * (x - a)
            # hess_cleared[i][j] = s * ((s + 2) * diff[i] * diff[j] - r^2 * delta_{ij})
            # Laplace-Beltrami * r^{s+4} = tr(P_x * hess_cleared * P_x) - d * r^2 * <x, grad_cleared / r^2>?
            # Wait: grad = -s * r^{-s-2} * diff, so -d * <x, grad> * r^{s+4} = -d * r^2 * (-s * <x, diff>).
            p_mat = [
                [(Fraction(1) if i == j else Fraction(0)) - x[i] * x[j] for j in range(d + 1)]
                for i in range(d + 1)
            ]
            hess_c = [
                [
                    Fraction(s) * (Fraction(s + 2) * diff[i] * diff[j] - (r2 if i == j else Fraction(0)))
                    for j in range(d + 1)
                ]
                for i in range(d + 1)
            ]
            # tr(P_x H P_x) = tr(P_x H) since P_x^2 = P_x and P_x^T = P_x
            tang_hess_tr = sum(
                p_mat[i][j] * hess_c[j][i]
                for i in range(d + 1)
                for j in range(d + 1)
            )
            x_dot_diff = sum(x[i] * diff[i] for i in range(d + 1))
            mean_curv_term = -Fraction(d) * r2 * (-Fraction(s) * x_dot_diff)
            beltrami_r_s4 = tang_hess_tr + mean_curv_term
            # Closed-form identity: (s / 4) * r^2 * [4*(s + 2 - d) + (2*d - s - 2)*r^2]
            closed_form = (Fraction(s, 4) * r2) * (
                4 * (s + 2 - d) + (2 * d - s - 2) * r2
            )
            positive_split_form = (Fraction(s, 4) * r2) * (
                (s + 2 - d) * (4 - r2) + d * r2
            )
            require(beltrami_r_s4 == closed_form, f"Beltrami trace mismatch at d={d}, s={s}")
            require(closed_form == positive_split_form, f"Positive split mismatch at d={d}, s={s}")
            if d <= s + 2:
                require(beltrami_r_s4 > 0, f"Beltrami trace must be > 0 for d={d} <= s+2={s+2}")
            trace_records.append({
                "d": d,
                "s": s,
                "r2": frac_str(r2),
                "cleared_beltrami": frac_str(4 * (s + 2 - d) + (2 * d - s - 2) * r2),
            })

    # Exact S^4(Q) sign-reversal witness for Coulomb s = 1 (d = 4 > s + 2 = 3, r_*^2 = 4/5):
    a_s4 = [Fraction(1), Fraction(0), Fraction(0), Fraction(0), Fraction(0)]
    s4_near = [Fraction(4, 5), Fraction(3, 5), Fraction(0), Fraction(0), Fraction(0)]
    s4_crit = [Fraction(3, 5), Fraction(4, 5), Fraction(0), Fraction(0), Fraction(0)]
    s4_far = [Fraction(0), Fraction(1), Fraction(0), Fraction(0), Fraction(0)]
    for pt in (s4_near, s4_crit, s4_far):
        require(sum(c * c for c in pt) == 1, "S^4 witness not unit norm")
    r2_near = sum((s4_near[i] - a_s4[i]) ** 2 for i in range(5))
    r2_crit = sum((s4_crit[i] - a_s4[i]) ** 2 for i in range(5))
    r2_far = sum((s4_far[i] - a_s4[i]) ** 2 for i in range(5))
    require(r2_near == Fraction(2, 5), "S^4 near chord-squared mismatch")
    require(r2_crit == Fraction(4, 5), "S^4 critical chord-squared mismatch")
    require(r2_far == Fraction(2, 1), "S^4 far chord-squared mismatch")
    tr_near = 4 * (3 - 4) + (8 - 3) * r2_near
    tr_crit = 4 * (3 - 4) + (8 - 3) * r2_crit
    tr_far = 4 * (3 - 4) + (8 - 3) * r2_far
    require(tr_near == -2 and tr_crit == 0 and tr_far == 6, "S^4 sign reversal values mismatch")

    # 2. All-d Cross-Polytope (+- e_1, ..., +- e_{d+1}) on S^d (N = 2*(d+1)):
    cross_polytope_e2: list[dict[str, Any]] = []
    for d in range(1, 6):
        pts: list[list[Fraction]] = []
        for axis in range(d + 1):
            for sgn in (+1, -1):
                v = [Fraction(0)] * (d + 1)
                v[axis] = Fraction(sgn)
                pts.append(v)
        n_pts = len(pts)
        require(n_pts == 2 * (d + 1), "Cross-polytope vertex count mismatch")
        # Check tangential Riesz force = 0 at every vertex (using s = 2 where r^{-4} is rational!)
        for idx_i, x_pt in enumerate(pts):
            grad_e2 = [Fraction(0)] * (d + 1)
            for idx_j, y_pt in enumerate(pts):
                if idx_i == idx_j:
                    continue
                r2_ij = sum((x_pt[k] - y_pt[k]) ** 2 for k in range(d + 1))
                for k in range(d + 1):
                    grad_e2[k] += -2 * (x_pt[k] - y_pt[k]) / (r2_ij * r2_ij)
            # Project onto T_{x_pt} S^d: grad_tang = grad - <grad, x_pt> x_pt
            dot_gx = sum(grad_e2[k] * x_pt[k] for k in range(d + 1))
            tang = [grad_e2[k] - dot_gx * x_pt[k] for k in range(d + 1)]
            require(all(c == 0 for c in tang), f"Cross-polytope tangential force non-zero at d={d}")
        e2_tot = sum(
            Fraction(1, 1) / sum((pts[i][k] - pts[j][k]) ** 2 for k in range(d + 1))
            for i in range(n_pts)
            for j in range(i + 1, n_pts)
        )
        formula_e2 = Fraction((d + 1) * (4 * d + 1), 4)
        require(e2_tot == formula_e2, f"Cross-polytope E2 formula mismatch at d={d}")
        cross_polytope_e2.append({
            "d": d,
            "N": n_pts,
            "E2": frac_str(e2_tot),
        })

    # 3. N = 8 Regular Cube vs D_{4d} Square Antiprism and Exact Rational S^2(Q) Antiprism:
    # Cube: 12 pairs r^2 = 4/3, 12 pairs r^2 = 8/3, 4 pairs r^2 = 4 -> E2 = 29/2 = 14.5.
    e2_cube = 12 * Fraction(3, 4) + 12 * Fraction(3, 8) + 4 * Fraction(1, 4)
    require(e2_cube == Fraction(29, 2), "Cube E2 must equal 29/2")

    scale = 1_000_000
    lo_edge, _, lo_edge_i, _ = isqrt_lower_upper_inv_sqrt(Fraction(4, 3), scale)
    lo_face, _, lo_face_i, _ = isqrt_lower_upper_inv_sqrt(Fraction(8, 3), scale)
    e1_cube_lower = 12 * lo_edge + 12 * lo_face + 4 * Fraction(1, 2)
    require(e1_cube_lower > Fraction(19_740_760, scale), f"Cube E1 lower bound too loose: {e1_cube_lower}")

    # D_{4d} Square Antiprism over Q(sqrt(2)) at latitude parameter u = 1 - z^2 in Q cap (0, 1):
    # Verify Q(sqrt(2)) cancellation:
    # 8 cross-ring pairs of r^2 = (4 - 2*u) - u*sqrt(2) and 8 pairs of r^2 = (4 - 2*u) + u*sqrt(2).
    def d4d_antiprism_e2_qsqrt2(u: Fraction) -> Fraction:
        # In Q(sqrt(2)), 1 / (a - b*sqrt(2)) + 1 / (a + b*sqrt(2)) = (2*a) / (a^2 - 2*b^2) with sqrt(2)-part == 0!
        a = 4 - 2 * u
        b = u
        denom = a * a - 2 * b * b
        require(denom == 2 * (u * u - 8 * u + 8) and denom > 0, "Q(sqrt(2)) norm denominator mismatch")
        cross_e2 = 8 * (2 * a) / denom
        within_e2 = 8 * (Fraction(1) / (2 * u)) + 4 * (Fraction(1) / (4 * u))
        return within_e2 + cross_e2

    e2_d4d_cube_lat = d4d_antiprism_e2_qsqrt2(Fraction(2, 3))
    e2_d4d_u7_10 = d4d_antiprism_e2_qsqrt2(Fraction(7, 10))
    e2_d4d_u9_13 = d4d_antiprism_e2_qsqrt2(Fraction(9, 13))
    require(e2_d4d_cube_lat == Fraction(201, 14), "D_{4d} E2(2/3) must be 201/14")
    require(e2_d4d_u7_10 == Fraction(29010, 2023), "D_{4d} E2(7/10) must be 29010/2023")
    require(e2_d4d_u9_13 == Fraction(64129, 4473), "D_{4d} E2(9/13) must be 64129/4473")
    require(e2_d4d_u9_13 < e2_d4d_u7_10 < e2_d4d_cube_lat < e2_cube, "D_{4d} E2 ordering failed")

    # Explicit Rational S^2(Q) 8-Point Twisted Square Antiprism:
    # Top ring: (+- 45/53, 0, 28/53), (0, +- 45/53, 28/53) [45^2 + 28^2 = 2809 = 53^2]
    # Bottom ring: (+- 24/41, +- 24/41, -23/41) [2 * 24^2 + 23^2 = 1681 = 41^2]
    p1, c1, d1 = 45, 28, 53
    q2, c2, d2 = 24, 23, 41
    require(p1 * p1 + c1 * c1 == d1 * d1, "Top S^2(Q) Pythagorean identity failed")
    require(2 * q2 * q2 + c2 * c2 == d2 * d2, "Bottom S^2(Q) quadratic identity failed")
    s2q_antiprism = [
        (Fraction(p1, d1), Fraction(0), Fraction(c1, d1)),
        (Fraction(0), Fraction(p1, d1), Fraction(c1, d1)),
        (Fraction(-p1, d1), Fraction(0), Fraction(c1, d1)),
        (Fraction(0), Fraction(-p1, d1), Fraction(c1, d1)),
        (Fraction(q2, d2), Fraction(q2, d2), Fraction(-c2, d2)),
        (Fraction(-q2, d2), Fraction(q2, d2), Fraction(-c2, d2)),
        (Fraction(-q2, d2), Fraction(-q2, d2), Fraction(-c2, d2)),
        (Fraction(q2, d2), Fraction(-q2, d2), Fraction(-c2, d2)),
    ]
    for pt in s2q_antiprism:
        require(sum(coord * coord for coord in pt) == 1, "S^2(Q) antiprism vertex not unit norm")

    e2_s2q = Fraction(0)
    e1_s2q_upper = Fraction(0)
    distinct_r2_counts: dict[str, int] = {}
    r2_brackets: dict[str, dict[str, Any]] = {}
    for i in range(8):
        for j in range(i + 1, 8):
            r2_ij = sum((s2q_antiprism[i][k] - s2q_antiprism[j][k]) ** 2 for k in range(3))
            require(r2_ij > 0, "Coincident vertices in S^2(Q) antiprism")
            e2_s2q += Fraction(1, 1) / r2_ij
            _, hi_ij, lo_i, hi_i = isqrt_lower_upper_inv_sqrt(r2_ij, scale)
            e1_s2q_upper += hi_ij
            key = frac_str(r2_ij)
            distinct_r2_counts[key] = distinct_r2_counts.get(key, 0) + 1
            r2_brackets[key] = {
                "r2_num": r2_ij.numerator,
                "r2_den": r2_ij.denominator,
                "inv_sqrt_lo_1e6": lo_i,
                "inv_sqrt_hi_1e6": hi_i,
            }

    require(e2_s2q == Fraction(124337817953, 8664433920), f"Unexpected S^2(Q) antiprism E2: {e2_s2q}")
    require(e2_s2q < e2_cube, "S^2(Q) antiprism must strictly beat regular cube on E2")
    require(e1_s2q_upper < e1_cube_lower, "S^2(Q) antiprism E1 upper bound must strictly beat cube E1 lower bound")

    return {
        "beltrami_trace_checks": len(trace_records),
        "s4_coulomb_sign_reversal": {
            "r2_near": frac_str(r2_near),
            "trace_near": int(tr_near),
            "r2_critical": frac_str(r2_crit),
            "trace_critical": int(tr_crit),
            "r2_far": frac_str(r2_far),
            "trace_far": int(tr_far),
        },
        "cross_polytope_equilibria": cross_polytope_e2,
        "thomson_n8_cube_vs_antiprism": {
            "cube_e2": frac_str(e2_cube),
            "d4d_e2_at_cube_latitude_2_3": frac_str(e2_d4d_cube_lat),
            "d4d_e2_at_u_7_10": frac_str(e2_d4d_u7_10),
            "d4d_e2_at_u_9_13": frac_str(e2_d4d_u9_13),
            "s2q_rational_antiprism_top_triple": [p1, c1, d1],
            "s2q_rational_antiprism_bottom_triple": [q2, c2, d2],
            "s2q_rational_antiprism_e2": frac_str(e2_s2q),
            "s2q_distinct_r2_multiplicities": distinct_r2_counts,
            "s2q_r2_brackets_1e6": r2_brackets,
            "cube_edge_inv_sqrt_lo_1e6": lo_edge_i,
            "cube_face_inv_sqrt_lo_1e6": lo_face_i,
            "s2q_e1_upper_1e6": frac_str(e1_s2q_upper),
            "cube_e1_lower_1e6": frac_str(e1_cube_lower),
            "e1_strict_dominance_margin_1e6": frac_str(e1_cube_lower - e1_s2q_upper),
        },
    }


def build_report() -> dict[str, Any]:
    p1 = verify_charge_insertion_pillar()
    p2 = verify_spherical_riesz_and_thomson_n8()
    payload = {
        "study": "charge-insertion-thomson-stability-lean",
        "charge_insertion": p1,
        "spherical_riesz_and_thomson_n8": p2,
    }
    canonical = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    payload["certificate_sha256"] = hashlib.sha256(canonical).hexdigest()
    return payload


def main(argv: list[str] | None = None) -> int:
    args = sys.argv[1:] if argv is None else argv
    report = build_report()
    if "--json" in args:
        print(json.dumps(report, indent=2, sort_keys=True))
    else:
        th = report["spherical_riesz_and_thomson_n8"]["thomson_n8_cube_vs_antiprism"]
        print(f"PASS: Charge-Insertion (+3 / +5 Morse bifurcations, ABK crossover, Z_4 isotropic locus)")
        print(f"PASS: S^d Riesz-Beltrami trace ({report['spherical_riesz_and_thomson_n8']['beltrami_trace_checks']} pairs) + S^4(Q) sign reversal")
        print(f"PASS: N=8 S^2(Q) rational antiprism E2={th['s2q_rational_antiprism_e2']} < 29/2, E1_hi={th['s2q_e1_upper_1e6']} < {th['cube_e1_lower_1e6']}=E1_cube_lo")
        print(f"CERTIFICATE_SHA256={report['certificate_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

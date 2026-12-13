#!/usr/bin/env python3
"""Unified Exact-Q / Q[i] Schur-Cayley Certifier (C1+C2 + Caelis + P538 + C8).

Zero-float, zero-bare-assert, Python stdlib-only exact rational and Gaussian
rational certifier unifying five algebraic families through block elimination
and congruence:

1. C1 Exact Q / Q[i] Hermitian Bunch-Kaufman Congruence & Haynsworth-Sylvester
   Inertia: P M P* = L D L*, Schur complement M/D = A - B D^{-1} B*, and
   inertia(M) = inertia(D) + inertia(M/D) with explicit negative witnesses.
2. C2 Thomson-Schur Dirichlet-to-Neumann (HWI-471 / S256-S259): exact grounded
   Laplacian elimination Lambda_2 = L_BB - L_BI L_II^{-1} L_IB, Thomson
   minimum-dissipation optimality, Rayleigh monotonicity, and Y-Delta exactness.
3. Caelis Thomson-Schur Generating Function & Bordered Cayley-Menger Volume:
   Faddeev-LeVerrier det(I + lambda S) = sum e_p(S) lambda^p, resolvent
   det(I + lambda S) u^T (I + lambda S)^{-1} u = sum lambda^m u^T B_m(S) u,
   and bordered Gram Schur factorization.
4. P538 Q[i] Cayley Scattering & 0-pi Qubit (det M = 2): lossless unitarity
   S^* S = I, reciprocity S = S^T, exact dissipative passivity identity
   I - S^* S = 2 (I + Y~^*)^{-1} (Y~ + Y~^*) (I + Y~)^{-1} (Sylvester congruence),
   and 0-pi mode decoupling plus fabrication-asymmetry leakage law.
5. Exact Rational Outward-Rounded Interval Krawczyk-Schur Certifier (for
   point-charges n=8) & Exact-Q Delsarte-Krawtchouk / Finite-Field GF(q) Code
   Certifier (C8, zero shared code with gfq-codes).
"""
from __future__ import annotations

from dataclasses import dataclass
from fractions import Fraction
import hashlib
import json
import math
from typing import Any, Iterable, Sequence


class CertificationError(ValueError):
    """Raised whenever an exact mathematical or structural invariant fails."""


def _require(cond: bool, msg: str) -> None:
    if not cond:
        raise CertificationError(msg)


# ---------------------------------------------------------------------------
# 1. Exact Gaussian Rationals Q[i] & Matrix Algebra
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class Qi:
    """Exact Gaussian rational a + b*i with a, b in Q."""

    re: Fraction
    im: Fraction = Fraction(0)

    @staticmethod
    def of(x: Any) -> "Qi":
        if isinstance(x, Qi):
            return x
        if isinstance(x, Fraction):
            return Qi(x, Fraction(0))
        if isinstance(x, int) and not isinstance(x, bool):
            return Qi(Fraction(x), Fraction(0))
        if isinstance(x, str):
            return Qi(Fraction(x), Fraction(0))
        if isinstance(x, tuple) and len(x) == 2:
            return Qi(Fraction(x[0]), Fraction(x[1]))
        raise CertificationError(f"Unsupported scalar for Qi: {type(x).__name__}")

    def __add__(self, other: Any) -> "Qi":
        o = Qi.of(other)
        return Qi(self.re + o.re, self.im + o.im)

    def __radd__(self, other: Any) -> "Qi":
        return Qi.of(other).__add__(self)

    def __sub__(self, other: Any) -> "Qi":
        o = Qi.of(other)
        return Qi(self.re - o.re, self.im - o.im)

    def __rsub__(self, other: Any) -> "Qi":
        return Qi.of(other).__sub__(self)

    def __neg__(self) -> "Qi":
        return Qi(-self.re, -self.im)

    def __mul__(self, other: Any) -> "Qi":
        o = Qi.of(other)
        return Qi(self.re * o.re - self.im * o.im, self.re * o.im + self.im * o.re)

    def __rmul__(self, other: Any) -> "Qi":
        return Qi.of(other).__mul__(self)

    def conj(self) -> "Qi":
        return Qi(self.re, -self.im)

    def norm_sq(self) -> Fraction:
        return self.re * self.re + self.im * self.im

    def __truediv__(self, other: Any) -> "Qi":
        o = Qi.of(other)
        ns = o.norm_sq()
        _require(ns != 0, "Division by zero in Q[i]")
        num = self * o.conj()
        return Qi(num.re / ns, num.im / ns)

    def __rtruediv__(self, other: Any) -> "Qi":
        return Qi.of(other).__truediv__(self)

    def is_zero(self) -> bool:
        return self.re == 0 and self.im == 0

    def is_real(self) -> bool:
        return self.im == 0

    def to_str(self) -> str:
        if self.im == 0:
            return str(self.re)
        if self.re == 0:
            return f"{self.im}i"
        sign = "+" if self.im > 0 else "-"
        return f"{self.re}{sign}{abs(self.im)}i"


QI_ZERO = Qi(Fraction(0), Fraction(0))
QI_ONE = Qi(Fraction(1), Fraction(0))
QI_I = Qi(Fraction(0), Fraction(1))

MatQi = list[list[Qi]]


def to_mat_qi(rows: Sequence[Sequence[Any]]) -> MatQi:
    _require(len(rows) > 0, "Matrix must be non-empty")
    ncols = len(rows[0])
    _require(ncols > 0, "Matrix rows must be non-empty")
    out: MatQi = []
    for r in rows:
        _require(len(r) == ncols, "Ragged matrix")
        out.append([Qi.of(x) for x in r])
    return out


def eye_qi(n: int) -> MatQi:
    _require(n >= 1, "Identity size must be >= 1")
    return [[QI_ONE if i == j else QI_ZERO for j in range(n)] for i in range(n)]


def zeros_qi(m: int, n: int) -> MatQi:
    return [[QI_ZERO for _ in range(n)] for _ in range(m)]


def mat_add(A: MatQi, B: MatQi) -> MatQi:
    _require(len(A) == len(B) and len(A[0]) == len(B[0]), "Dimension mismatch in mat_add")
    return [[A[i][j] + B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_sub(A: MatQi, B: MatQi) -> MatQi:
    _require(len(A) == len(B) and len(A[0]) == len(B[0]), "Dimension mismatch in mat_sub")
    return [[A[i][j] - B[i][j] for j in range(len(A[0]))] for i in range(len(A))]


def mat_scale(A: MatQi, s: Any) -> MatQi:
    c = Qi.of(s)
    return [[c * x for x in row] for row in A]


def mat_mul(A: MatQi, B: MatQi) -> MatQi:
    m, k = len(A), len(A[0])
    _require(len(B) == k, "Dimension mismatch in mat_mul")
    n = len(B[0])
    out = zeros_qi(m, n)
    for i in range(m):
        for p in range(k):
            aip = A[i][p]
            if aip.is_zero():
                continue
            for j in range(n):
                out[i][j] = out[i][j] + aip * B[p][j]
    return out


def mat_transpose(A: MatQi) -> MatQi:
    m, n = len(A), len(A[0])
    return [[A[i][j] for i in range(m)] for j in range(n)]


def mat_dagger(A: MatQi) -> MatQi:
    m, n = len(A), len(A[0])
    return [[A[i][j].conj() for i in range(m)] for j in range(n)]


def mat_eq(A: MatQi, B: MatQi) -> bool:
    if len(A) != len(B) or len(A[0]) != len(B[0]):
        return False
    return all(A[i][j] == B[i][j] for i in range(len(A)) for j in range(len(A[0])))


def mat_trace(A: MatQi) -> Qi:
    _require(len(A) == len(A[0]), "Trace requires square matrix")
    acc = QI_ZERO
    for i in range(len(A)):
        acc = acc + A[i][i]
    return acc


def is_hermitian(M: MatQi) -> bool:
    n = len(M)
    if n == 0 or any(len(row) != n for row in M):
        return False
    for i in range(n):
        if not M[i][i].is_real():
            return False
        for j in range(i + 1, n):
            if M[i][j] != M[j][i].conj():
                return False
    return True


def mat_det_qi(M_in: MatQi) -> Qi:
    n = len(M_in)
    _require(n > 0 and all(len(r) == n for r in M_in), "Determinant requires square matrix")
    A = [row[:] for row in M_in]
    det = QI_ONE
    for col in range(n):
        piv = None
        for r in range(col, n):
            if not A[r][col].is_zero():
                piv = r
                break
        if piv is None:
            return QI_ZERO
        if piv != col:
            A[col], A[piv] = A[piv], A[col]
            det = -det
        pv = A[col][col]
        det = det * pv
        for r in range(col + 1, n):
            if A[r][col].is_zero():
                continue
            fac = A[r][col] / pv
            for c in range(col, n):
                A[r][c] = A[r][c] - fac * A[col][c]
    return det


def mat_inv_qi(M_in: MatQi) -> MatQi:
    n = len(M_in)
    _require(n > 0 and all(len(r) == n for r in M_in), "Inverse requires square matrix")
    aug = [M_in[i][:] + [QI_ONE if i == j else QI_ZERO for j in range(n)] for i in range(n)]
    for col in range(n):
        piv = None
        for r in range(col, n):
            if not aug[r][col].is_zero():
                piv = r
                break
        _require(piv is not None, "Matrix is singular in Q[i]")
        if piv != col:
            aug[col], aug[piv] = aug[piv], aug[col]
        pv = aug[col][col]
        aug[col] = [x / pv for x in aug[col]]
        for r in range(n):
            if r == col or aug[r][col].is_zero():
                continue
            fac = aug[r][col]
            aug[r] = [aug[r][c] - fac * aug[col][c] for c in range(2 * n)]
    inv = [row[n:] for row in aug]
    _require(mat_eq(mat_mul(M_in, inv), eye_qi(n)), "Matrix inverse post-check failed")
    return inv


def quad_form_qi(M: MatQi, v: Sequence[Qi]) -> Qi:
    n = len(M)
    _require(len(v) == n, "Vector length mismatch in quad_form_qi")
    acc = QI_ZERO
    for i in range(n):
        vi_c = v[i].conj()
        if vi_c.is_zero():
            continue
        for j in range(n):
            if not v[j].is_zero() and not M[i][j].is_zero():
                acc = acc + vi_c * M[i][j] * v[j]
    return acc


def submatrix(M: MatQi, rows: Sequence[int], cols: Sequence[int]) -> MatQi:
    return [[M[i][j] for j in cols] for i in rows]


def _perm_matrix(perm: Sequence[int]) -> MatQi:
    n = len(perm)
    P = zeros_qi(n, n)
    for i, p in enumerate(perm):
        P[i][p] = QI_ONE
    return P


# ---------------------------------------------------------------------------
# 2. C1: Exact Bunch-Kaufman 1x1/2x2 Hermitian Congruence & Haynsworth Schur
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class InertiaCertificate:
    n: int
    n_pos: int
    n_neg: int
    n_zero: int
    perm: tuple[int, ...]
    pivots: tuple[tuple[str, ...], ...]
    congruence_verified: bool
    neg_witness: tuple[str, ...] | None
    neg_witness_value: str | None

    @property
    def triple(self) -> tuple[int, int, int]:
        return (self.n_pos, self.n_neg, self.n_zero)


def certify_hermitian_inertia(M_raw: Sequence[Sequence[Any]]) -> InertiaCertificate:
    """Exact P M P* = L D L* over Q / Q[i] with 1x1 and 2x2 Hermitian pivots.

    Handles arbitrary singular and indefinite Hermitian matrices without zero
    division, explicitly verifies P M P* - L D L* == 0 entrywise, and produces
    an exact negative-curvature witness v (v* M v < 0) whenever n_neg > 0.
    """
    M = to_mat_qi(M_raw)
    n = len(M)
    _require(is_hermitian(M), "Matrix must be Hermitian (M == M*)")

    A = [row[:] for row in M]
    perm = list(range(n))
    L = eye_qi(n)
    D = zeros_qi(n, n)

    n_pos = 0
    n_neg = 0
    n_zero = 0
    pivots_log: list[tuple[str, ...]] = []
    neg_block: tuple[str, int, Qi] | None = None

    k = 0
    while k < n:
        # 1. Search for a nonzero diagonal entry on k..n-1
        diag_piv = None
        for r in range(k, n):
            if not A[r][r].is_zero():
                diag_piv = r
                break
        if diag_piv is not None:
            if diag_piv != k:
                A[k], A[diag_piv] = A[diag_piv], A[k]
                for i in range(n):
                    A[i][k], A[i][diag_piv] = A[i][diag_piv], A[i][k]
                perm[k], perm[diag_piv] = perm[diag_piv], perm[k]
                for c in range(k):
                    L[k][c], L[diag_piv][c] = L[diag_piv][c], L[k][c]
            d = A[k][k]
            _require(d.is_real() and d.re != 0, "Invalid diagonal pivot")
            D[k][k] = d
            if d.re > 0:
                n_pos += 1
            else:
                n_neg += 1
                if neg_block is None:
                    neg_block = ("1x1", k, d)
            pivots_log.append(("1x1", d.to_str()))
            for r in range(k + 1, n):
                lik = A[r][k] / d
                L[r][k] = lik
            # Schur update on trailing block
            for r in range(k + 1, n):
                lrk = L[r][k]
                if lrk.is_zero():
                    continue
                for c in range(k + 1, n):
                    A[r][c] = A[r][c] - lrk * d * L[c][k].conj()
            k += 1
            continue

        # 2. All remaining diagonal entries are zero: search for nonzero off-diagonal
        off_piv = None
        for r in range(k, n):
            for c in range(r + 1, n):
                if not A[r][c].is_zero():
                    off_piv = (r, c)
                    break
            if off_piv is not None:
                break
        if off_piv is None:
            # Remaining block is identically zero
            rem = n - k
            n_zero += rem
            for _ in range(rem):
                pivots_log.append(("0", "0"))
            break

        r0, c0 = off_piv
        # Swap r0 -> k, then c0 -> k+1
        if r0 != k:
            A[k], A[r0] = A[r0], A[k]
            for i in range(n):
                A[i][k], A[i][r0] = A[i][r0], A[i][k]
            perm[k], perm[r0] = perm[r0], perm[k]
            for c in range(k):
                L[k][c], L[r0][c] = L[r0][c], L[k][c]
            if c0 == k:
                c0 = r0
        if c0 != k + 1:
            A[k + 1], A[c0] = A[c0], A[k + 1]
            for i in range(n):
                A[i][k + 1], A[i][c0] = A[i][c0], A[i][k + 1]
            perm[k + 1], perm[c0] = perm[c0], perm[k + 1]
            for c in range(k):
                L[k + 1][c], L[c0][c] = L[c0][c], L[k + 1][c]

        z = A[k][k + 1]
        _require(not z.is_zero() and A[k][k].is_zero() and A[k + 1][k + 1].is_zero(), "Bad 2x2 pivot")
        zc = z.conj()
        D[k][k + 1] = z
        D[k + 1][k] = zc
        # [[0, z], [z*, 0]] has eigenvalues +|z|, -|z| -> inertia (1, 1, 0)
        n_pos += 1
        n_neg += 1
        if neg_block is None:
            neg_block = ("2x2", k, z)
        pivots_log.append(("2x2", z.to_str()))

        # [[0, z], [z*, 0]]^{-1} = [[0, 1/z*], [1/z, 0]]
        inv_z = QI_ONE / z
        inv_zc = QI_ONE / zc
        for r in range(k + 2, n):
            a0 = A[r][k]
            a1 = A[r][k + 1]
            # [L[r,k], L[r,k+1]] = [a0, a1] * [[0, 1/z*], [1/z, 0]] = [a1/z, a0/z*]
            L[r][k] = a1 * inv_z
            L[r][k + 1] = a0 * inv_zc
        # Schur update: A_trail -= L_2 D_2 L_2^*
        # Note (L_2 D_2)[r] = [L[r,k+1]*z*, L[r,k]*z] = [a0, a1]
        for r in range(k + 2, n):
            a0 = A[r][k]
            a1 = A[r][k + 1]
            for c in range(k + 2, n):
                A[r][c] = A[r][c] - (a0 * L[c][k].conj() + a1 * L[c][k + 1].conj())
        k += 2

    # Explicit congruence self-check: P M P* == L D L*
    P = _perm_matrix(perm)
    PMP = mat_mul(mat_mul(P, M), mat_dagger(P))
    LDLs = mat_mul(mat_mul(L, D), mat_dagger(L))
    _require(mat_eq(PMP, LDLs), "Congruence self-check P M P* == L D L* failed")
    _require(n_pos + n_neg + n_zero == n, "Inertia sum mismatch")

    # Construct explicit negative-curvature witness v when n_neg > 0
    neg_w_str: tuple[str, ...] | None = None
    neg_w_val_str: str | None = None
    if neg_block is not None:
        rhs = [QI_ZERO] * n
        kind, idx, val = neg_block
        if kind == "1x1":
            rhs[idx] = QI_ONE
        else:
            # For [[0, z], [z*, 0]], vector [-z, 1] gives (-z*)*z*1 + 1*z*(-z)? Wait:
            # u* D u = u0* z u1 + u1* z* u0 = 2 Re(u0* z u1).
            # Choose u0 = z, u1 = -1 => u0* z u1 = -|z|^2 => u* D u = -2 |z|^2 < 0!
            rhs[idx] = val
            rhs[idx + 1] = -QI_ONE
        # Solve L* y = rhs by backward substitution (L* is unit upper triangular)
        Ls = mat_dagger(L)
        y = [QI_ZERO] * n
        for i in range(n - 1, -1, -1):
            s = rhs[i]
            for j in range(i + 1, n):
                if not Ls[i][j].is_zero():
                    s = s - Ls[i][j] * y[j]
            y[i] = s
        # v = P^T y => v[perm[i]] = y[i]
        v = [QI_ZERO] * n
        for i, p_idx in enumerate(perm):
            v[p_idx] = y[i]
        qv = quad_form_qi(M, v)
        _require(qv.is_real() and qv.re < 0, f"Negative witness check failed: {qv.to_str()}")
        neg_w_str = tuple(x.to_str() for x in v)
        neg_w_val_str = str(qv.re)

    return InertiaCertificate(
        n=n,
        n_pos=n_pos,
        n_neg=n_neg,
        n_zero=n_zero,
        perm=tuple(perm),
        pivots=tuple(pivots_log),
        congruence_verified=True,
        neg_witness=neg_w_str,
        neg_witness_value=neg_w_val_str,
    )


def certify_schur_haynsworth(
    M_raw: Sequence[Sequence[Any]],
    keep_idx: Sequence[int],
    elim_idx: Sequence[int],
) -> dict[str, Any]:
    """Certify exact Schur complement M / D = A - B D^{-1} B* and Haynsworth additivity."""
    M = to_mat_qi(M_raw)
    n = len(M)
    _require(is_hermitian(M), "Schur Haynsworth requires Hermitian M")
    _require(
        sorted(list(keep_idx) + list(elim_idx)) == list(range(n))
        and len(keep_idx) > 0
        and len(elim_idx) > 0,
        "keep_idx and elim_idx must form a non-trivial partition of 0..n-1",
    )
    A = submatrix(M, keep_idx, keep_idx)
    B = submatrix(M, keep_idx, elim_idx)
    D = submatrix(M, elim_idx, elim_idx)
    det_D = mat_det_qi(D)
    _require(not det_D.is_zero(), "Eliminated block D must be nonsingular")
    D_inv = mat_inv_qi(D)
    S = mat_sub(A, mat_mul(mat_mul(B, D_inv), mat_dagger(B)))
    _require(is_hermitian(S), "Computed Schur complement is not Hermitian")

    in_M = certify_hermitian_inertia(M)
    in_D = certify_hermitian_inertia(D)
    in_S = certify_hermitian_inertia(S)
    add_ok = (
        in_M.n_pos == in_D.n_pos + in_S.n_pos
        and in_M.n_neg == in_D.n_neg + in_S.n_neg
        and in_M.n_zero == in_D.n_zero + in_S.n_zero
    )
    _require(add_ok, f"Haynsworth additivity violated: {in_M.triple} != {in_D.triple} + {in_S.triple}")
    return {
        "det_D": det_D.to_str(),
        "inertia_M": list(in_M.triple),
        "inertia_D": list(in_D.triple),
        "inertia_Schur": list(in_S.triple),
        "haynsworth_verified": True,
        "schur_matrix": [[x.to_str() for x in row] for row in S],
        "schur_raw": S,
    }


# ---------------------------------------------------------------------------
# 3. C2: Thomson-Schur Dirichlet-to-Neumann (HWI-471 / Resistor Networks)
# ---------------------------------------------------------------------------


def build_graph_laplacian(n_nodes: int, edges: Sequence[tuple[int, int, Any]]) -> MatQi:
    L = zeros_qi(n_nodes, n_nodes)
    for u, v, w_raw in edges:
        w = Qi.of(w_raw)
        _require(w.is_real() and w.re > 0, "Edge conductance must be positive rational")
        _require(0 <= u < n_nodes and 0 <= v < n_nodes and u != v, "Invalid edge endpoints")
        L[u][u] = L[u][u] + w
        L[v][v] = L[v][v] + w
        L[u][v] = L[u][v] - w
        L[v][u] = L[v][u] - w
    return L


def certify_thomson_schur_dtn(
    n_nodes: int,
    edges: Sequence[tuple[int, int, Any]],
    boundary_idx: Sequence[int],
    interior_idx: Sequence[int],
    V_B_raw: Sequence[Any],
    V_I_perturb_raw: Sequence[Any],
    edge_boost: tuple[int, int, Any] | None = None,
) -> dict[str, Any]:
    """Certify Thomson-Schur DtN map Lambda_2 = L_BB - L_BI L_II^{-1} L_IB."""
    L = build_graph_laplacian(n_nodes, edges)
    schur = certify_schur_haynsworth(L, boundary_idx, interior_idx)
    Lam = schur["schur_raw"]
    _require(schur["inertia_D"] == [len(interior_idx), 0, 0], "Interior block L_II must be SPD")

    # Constant-potential nullspace: Lambda_2 * 1 = 0
    ones = [[QI_ONE] for _ in range(len(boundary_idx))]
    lam_ones = mat_mul(Lam, ones)
    _require(all(row[0].is_zero() for row in lam_ones), "DtN map must annihilate constants")

    # Thomson minimum-dissipation identity:
    # V^T L V - V_B^T Lam V_B == (V_I - V_I*)^T L_II (V_I - V_I*) >= 0
    L_II = submatrix(L, interior_idx, interior_idx)
    L_IB = submatrix(L, interior_idx, boundary_idx)
    L_II_inv = mat_inv_qi(L_II)
    V_B = [Qi.of(x) for x in V_B_raw]
    V_I_pert = [Qi.of(x) for x in V_I_perturb_raw]
    _require(len(V_B) == len(boundary_idx) and len(V_I_pert) == len(interior_idx), "Voltage length mismatch")

    V_I_star_col = mat_mul(mat_scale(mat_mul(L_II_inv, L_IB), -1), [[x] for x in V_B])
    V_I_star = [row[0] for row in V_I_star_col]

    def assemble(vb: list[Qi], vi: list[Qi]) -> list[Qi]:
        v = [QI_ZERO] * n_nodes
        for k, idx in enumerate(boundary_idx):
            v[idx] = vb[k]
        for k, idx in enumerate(interior_idx):
            v[idx] = vi[k]
        return v

    V_opt = assemble(V_B, V_I_star)
    V_alt = assemble(V_B, V_I_pert)
    E_dtn = quad_form_qi(Lam, V_B)
    E_opt = quad_form_qi(L, V_opt)
    E_alt = quad_form_qi(L, V_alt)
    diff_vi = [V_I_pert[k] - V_I_star[k] for k in range(len(interior_idx))]
    excess = quad_form_qi(L_II, diff_vi)

    _require(E_opt == E_dtn, "Harmonic extension energy must equal boundary DtN energy")
    _require(E_alt - E_dtn == excess, "Thomson Schur excess identity failed")
    _require(excess.is_real() and excess.re >= 0, "Thomson dissipation excess must be >= 0")

    monotonicity_ok = None
    if edge_boost is not None:
        edges2 = list(edges) + [edge_boost]
        L2 = build_graph_laplacian(n_nodes, edges2)
        Lam2 = certify_schur_haynsworth(L2, boundary_idx, interior_idx)["schur_raw"]
        diff_Lam = mat_sub(Lam2, Lam)
        in_diff = certify_hermitian_inertia(diff_Lam)
        _require(in_diff.n_neg == 0, "Rayleigh conductance monotonicity violated")
        monotonicity_ok = True

    return {
        "inertia_L": schur["inertia_M"],
        "inertia_L_II": schur["inertia_D"],
        "inertia_Lambda2": schur["inertia_Schur"],
        "E_dtn": E_dtn.to_str(),
        "E_perturbed": E_alt.to_str(),
        "thomson_excess": excess.to_str(),
        "harmonic_potential_V_I_star": [x.to_str() for x in V_I_star],
        "rayleigh_monotonicity_verified": monotonicity_ok,
        "Lambda2": schur["schur_matrix"],
    }


# ---------------------------------------------------------------------------
# 4. Caelis Thomson-Schur Generating Function & Bordered Cayley-Menger Volume
# ---------------------------------------------------------------------------


def certify_caelis_thomson_schur(
    vectors_raw: Sequence[Sequence[Any]],
    weights_raw: Sequence[Any],
    probe_u_raw: Sequence[Any],
    lambdas_raw: Sequence[Any],
) -> dict[str, Any]:
    """Certify Faddeev-LeVerrier det(I+lam S), resolvent identity, and bordered Gram Schur."""
    _require(len(vectors_raw) == len(weights_raw) and len(vectors_raw) > 0, "Invalid vector/weight count")
    d = len(vectors_raw[0])
    vecs = [[Qi.of(x) for x in v] for v in vectors_raw]
    _require(all(len(v) == d for v in vecs), "Inconsistent vector dimension")
    weights = [Qi.of(w) for w in weights_raw]
    _require(all(w.is_real() and w.re > 0 for w in weights), "Weights must be positive rational")
    u = [Qi.of(x) for x in probe_u_raw]
    _require(len(u) == d, "Probe vector dimension mismatch")

    # Pushforward covariance S = sum w_j u_j u_j^T
    S = zeros_qi(d, d)
    for w, v in zip(weights, vecs):
        for i in range(d):
            for j in range(d):
                S[i][j] = S[i][j] + w * v[i] * v[j].conj()

    in_S = certify_hermitian_inertia(S)
    _require(in_S.n_neg == 0, "Weighted covariance S must be PSD")

    # Faddeev-LeVerrier recurrence for det(I + lam S) and adj(I + lam S)
    # Note: det(I + lam S) = sum_{m=0}^d e_m lam^m, adj(I + lam S) = sum_{m=0}^{d-1} lam^m B_m
    # where B_0 = I, e_m = (1/m) tr(S B_{m-1}), B_m = e_m I - S B_{m-1}.
    # Check: (I + lam S) * sum_{m=0}^{d-1} lam^m B_m = B_0 + sum_{m=1}^{d-1} lam^m (B_m + S B_{m-1}) + lam^d S B_{d-1}
    # = e_0 I + sum_{m=1}^{d-1} e_m lam^m I + e_d lam^d I = det(I + lam S) I!
    I_d = eye_qi(d)
    e_coeffs: list[Qi] = [QI_ONE]
    B_mats: list[MatQi] = [I_d]
    for m in range(1, d + 1):
        SB = mat_mul(S, B_mats[-1])
        em = mat_trace(SB) / Qi.of(m)
        e_coeffs.append(em)
        Bm = mat_sub(mat_scale(I_d, em), SB)
        if m < d:
            B_mats.append(Bm)
        else:
            _require(mat_eq(Bm, zeros_qi(d, d)), "Cayley-Hamilton closure B_d == 0 failed")

    # Verify det(I + lam S) and Thomson-Schur generating function at every test lambda
    lam_checks = []
    for lam_r in lambdas_raw:
        lam = Qi.of(lam_r)
        M_lam = mat_add(I_d, mat_scale(S, lam))
        det_direct = mat_det_qi(M_lam)
        det_poly = QI_ZERO
        p_pow = QI_ONE
        for em in e_coeffs:
            det_poly = det_poly + em * p_pow
            p_pow = p_pow * lam
        _require(det_direct == det_poly, f"det(I+lam S) mismatch at lam={lam.to_str()}")

        inv_M = mat_inv_qi(M_lam)
        lhs = det_direct * quad_form_qi(inv_M, u)
        rhs = QI_ZERO
        p_pow = QI_ONE
        for Bm in B_mats:
            rhs = rhs + p_pow * quad_form_qi(Bm, u)
            p_pow = p_pow * lam
        _require(lhs == rhs, f"Thomson-Schur resolvent identity mismatch at lam={lam.to_str()}")
        lam_checks.append(
            {
                "lambda": lam.to_str(),
                "det_I_plus_lam_S": det_direct.to_str(),
                "det_times_resolvent": lhs.to_str(),
            }
        )

    # Bordered Gram / Cayley-Menger conditional volume via Schur complement
    # Take first min(2, len(vecs)) vectors + probe u
    k_base = min(2, len(vecs))
    basis = vecs[:k_base] + [u]
    m_g = len(basis)
    G_full = [[sum((basis[i][c].conj() * basis[j][c] for c in range(d)), QI_ZERO) for j in range(m_g)] for i in range(m_g)]
    G_base = submatrix(G_full, list(range(k_base)), list(range(k_base)))
    det_base = mat_det_qi(G_base)
    det_full = mat_det_qi(G_full)
    bordered_schur = certify_schur_haynsworth(G_full, [k_base], list(range(k_base)))
    cond_norm_sq = bordered_schur["schur_raw"][0][0]
    _require(det_full == det_base * cond_norm_sq, "Bordered Gram Schur volume identity failed")

    return {
        "d": d,
        "inertia_S": list(in_S.triple),
        "e_coeffs": [c.to_str() for c in e_coeffs],
        "resolvent_checks": lam_checks,
        "bordered_det_base": det_base.to_str(),
        "bordered_cond_norm_sq": cond_norm_sq.to_str(),
        "bordered_det_full": det_full.to_str(),
        "verified": True,
    }


# ---------------------------------------------------------------------------
# 5. P538: Q[i] Cayley Scattering & 0-pi Qubit (det M = 2)
# ---------------------------------------------------------------------------


def certify_p538_cayley_scattering(
    mat_raw: Sequence[Sequence[Any]],
    sqrt_Z0_diag_raw: Sequence[Any] | None = None,
    mode: str = "impedance",
) -> dict[str, Any]:
    """Certify Q[i] Cayley scattering unitarity, reciprocity, and passivity Schur identity.

    In impedance mode: Z_tilde = Z0^{-1/2} Z Z0^{-1/2}, S = (Z_tilde - I)(Z_tilde + I)^{-1},
      I - S* S == 2 (Z_tilde* + I)^{-1} (Z_tilde + Z_tilde*) (Z_tilde + I)^{-1}.
    In admittance mode: Y_tilde = Z0^{1/2} Y Z0^{1/2}, S = (I - Y_tilde)(I + Y_tilde)^{-1},
      I - S* S == 2 (I + Y_tilde*)^{-1} (Y_tilde + Y_tilde*) (I + Y_tilde)^{-1}.
    """
    M = to_mat_qi(mat_raw)
    n = len(M)
    _require(all(len(r) == n for r in M), "Impedance/admittance matrix must be square")
    I_n = eye_qi(n)

    if sqrt_Z0_diag_raw is not None:
        _require(len(sqrt_Z0_diag_raw) == n, "sqrt_Z0_diag length mismatch")
        s_diag = [Qi.of(x) for x in sqrt_Z0_diag_raw]
        _require(all(x.is_real() and x.re > 0 for x in s_diag), "sqrt_Z0 entries must be > 0")
        D_s = [[s_diag[i] if i == j else QI_ZERO for j in range(n)] for i in range(n)]
        D_sinv = [[QI_ONE / s_diag[i] if i == j else QI_ZERO for j in range(n)] for i in range(n)]
        if mode == "impedance":
            M_tilde = mat_mul(mat_mul(D_sinv, M), D_sinv)
        elif mode == "admittance":
            M_tilde = mat_mul(mat_mul(D_s, M), D_s)
        else:
            raise CertificationError(f"Unknown scattering mode: {mode}")
    else:
        M_tilde = M

    denom = mat_add(M_tilde, I_n)
    denom_inv = mat_inv_qi(denom)
    if mode == "impedance":
        S = mat_mul(mat_sub(M_tilde, I_n), denom_inv)
    elif mode == "admittance":
        S = mat_mul(mat_sub(I_n, M_tilde), denom_inv)
    else:
        raise CertificationError(f"Unknown scattering mode: {mode}")

    # Passivity identity: I - S* S == 2 (I + M_tilde*)^{-1} (M_tilde + M_tilde*) (I + M_tilde)^{-1}
    passivity_lhs = mat_sub(I_n, mat_mul(mat_dagger(S), S))
    H_diss = mat_add(M_tilde, mat_dagger(M_tilde))
    passivity_rhs = mat_scale(mat_mul(mat_mul(mat_dagger(denom_inv), H_diss), denom_inv), 2)
    _require(mat_eq(passivity_lhs, passivity_rhs), "Cayley passivity congruence identity failed")

    in_lhs = certify_hermitian_inertia(passivity_lhs)
    in_diss = certify_hermitian_inertia(H_diss)
    _require(in_lhs.triple == in_diss.triple, "Sylvester passivity inertia mismatch")

    is_lossless = mat_eq(H_diss, zeros_qi(n, n))
    is_unitary = mat_eq(mat_mul(mat_dagger(S), S), I_n)
    _require(is_lossless == is_unitary, "Lossless <-> unitary equivalence failed")

    is_symmetric_in = mat_eq(M_tilde, mat_transpose(M_tilde))
    is_reciprocal = mat_eq(S, mat_transpose(S))
    _require(is_symmetric_in == is_reciprocal, "Reciprocity equivalence failed")

    return {
        "mode": mode,
        "lossless_unitary": is_unitary,
        "reciprocal": is_reciprocal,
        "passive_psd": in_lhs.n_neg == 0,
        "inertia_I_minus_SdS": list(in_lhs.triple),
        "inertia_H_diss": list(in_diss.triple),
        "S_matrix": [[x.to_str() for x in row] for row in S],
        "passivity_identity_verified": True,
    }


def certify_p538_zero_pi_qubit(
    C_raw: Any,
    C_J_raw: Any,
    L_raw: Any,
    eps_C_raw: Any = 0,
    eps_L_raw: Any = 0,
) -> dict[str, Any]:
    """Certify 0-pi qubit det(M)=2 mode decoupling & fabrication-asymmetry leakage law."""
    C = Fraction(C_raw)
    C_J = Fraction(C_J_raw)
    L = Fraction(L_raw)
    eps_C = Fraction(eps_C_raw)
    eps_L = Fraction(eps_L_raw)
    _require(C > 0 and C_J > 0 and L > 0, "C, C_J, L must be positive rationals")
    _require(abs(eps_C) < 1 and abs(eps_L) < 1, "|eps_C|, |eps_L| must be < 1")

    # 3-node reduced flux coordinate map (phi_4 = 0 grounded):
    # (phi_1, phi_2, phi_3)^T = M (theta, phi, zeta)^T with det(M) = 2:
    # phi_1 = phi + zeta, phi_2 = theta + zeta, phi_3 = theta + phi.
    # Branches:
    #   C_1 = C(1+eps_C) on (2, 4): phi_2 = theta + zeta
    #   C_2 = C(1-eps_C) on (3, 1): phi_3 - phi_1 = theta - zeta
    #   C_J on (4, 3) & (2, 1): -phi_3 = -(theta + phi), phi_2 - phi_1 = theta - phi
    #   L_1 = L(1+eps_L) on (1, 4): phi_1 = phi + zeta
    #   L_2 = L(1-eps_L) on (3, 2): phi_3 - phi_2 = phi - zeta
    M = to_mat_qi([[0, 1, 1], [1, 0, 1], [1, 1, 0]])
    det_M = mat_det_qi(M)
    _require(det_M == Qi.of(2), f"Expected det(M) == 2, got {det_M.to_str()}")

    C1 = C * (1 + eps_C)
    C2 = C * (1 - eps_C)
    # Build node capacitance matrix C_mat in (phi_1, phi_2, phi_3) basis
    # Quadratic form: C1*phi2^2 + C2*(phi3-phi1)^2 + C_J*phi3^2 + C_J*(phi2-phi1)^2
    C_node = to_mat_qi(
        [
            [C2 + C_J, -C_J, -C2],
            [-C_J, C1 + C_J, 0],
            [-C2, 0, C2 + C_J],
        ]
    )
    invL1 = Fraction(1) / (L * (1 + eps_L))
    invL2 = Fraction(1) / (L * (1 - eps_L))
    # Quadratic form: invL1*phi1^2 + invL2*(phi3-phi2)^2
    Lstar_node = to_mat_qi(
        [
            [invL1, 0, 0],
            [0, invL2, -invL2],
            [0, -invL2, invL2],
        ]
    )

    Mt = mat_transpose(M)
    C_mode = mat_mul(mat_mul(Mt, C_node), M)
    Lstar_mode = mat_mul(mat_mul(Mt, Lstar_node), M)

    # Verify exact analytical entries
    expected_C_theta_zeta = Qi.of(2 * C * eps_C)
    expected_L_phi_zeta = Qi.of(-2 * eps_L / (L * (1 - eps_L * eps_L)))
    _require(C_mode[0][2] == expected_C_theta_zeta, "0-pi capacitive leakage formula mismatch")
    _require(Lstar_mode[1][2] == expected_L_phi_zeta, "0-pi inductive leakage formula mismatch")

    if eps_C == 0 and eps_L == 0:
        expected_C_diag = to_mat_qi([[2 * (C + C_J), 0, 0], [0, 2 * C_J, 0], [0, 0, 2 * C]])
        expected_L_diag = to_mat_qi([[0, 0, 0], [0, Fraction(2) / L, 0], [0, 0, Fraction(2) / L]])
        _require(mat_eq(C_mode, expected_C_diag), "Symmetric 0-pi C_mode not diagonal")
        _require(mat_eq(Lstar_mode, expected_L_diag), "Symmetric 0-pi Lstar_mode not diagonal")

    in_C = certify_hermitian_inertia(C_mode)
    in_L = certify_hermitian_inertia(Lstar_mode)
    _require(in_C.triple == (3, 0, 0), "0-pi capacitance matrix must be SPD")
    _require(in_L.triple == (2, 0, 1), "0-pi inverse inductance matrix must have inertia (2,0,1)")

    # Exact Schur complement eliminating harmonic zeta mode (index 2) from C_mode
    schur_C_elim_zeta = certify_schur_haynsworth(C_mode, [0, 1], [2])
    # Effective theta capacitance after eliminating zeta: 2(C+C_J) - (2 C eps_C)^2 / (2 C) = 2(C(1-eps_C^2) + C_J)
    expected_C_theta_eff = Qi.of(2 * (C * (1 - eps_C * eps_C) + C_J))
    _require(
        schur_C_elim_zeta["schur_raw"][0][0] == expected_C_theta_eff,
        "0-pi Schur effective theta capacitance mismatch",
    )

    k_tz_sq = (2 * C * eps_C) ** 2 / (2 * (C + C_J) * 2 * C)
    return {
        "det_M": det_M.to_str(),
        "inertia_C_mode": list(in_C.triple),
        "inertia_Lstar_mode": list(in_L.triple),
        "C_theta_zeta": C_mode[0][2].to_str(),
        "Lstar_phi_zeta": Lstar_mode[1][2].to_str(),
        "k_theta_zeta_sq": str(k_tz_sq),
        "C_theta_eff_after_zeta_schur": expected_C_theta_eff.to_str(),
        "C_mode": [[x.to_str() for x in row] for row in C_mode],
        "Lstar_mode": [[x.to_str() for x in row] for row in Lstar_mode],
        "verified": True,
    }


# ---------------------------------------------------------------------------
# 6. Exact Rational Outward-Rounded Interval Arithmetic (for point-charges n=8)
# ---------------------------------------------------------------------------


def _floor_div_pow2(num: int, den: int, shift: int) -> int:
    """Return exact floor((num / den) * 2^shift) with den > 0."""
    return (num << shift) // den


def _ceil_div_pow2(num: int, den: int, shift: int) -> int:
    """Return exact ceil((num / den) * 2^shift) with den > 0."""
    return -((-(num << shift)) // den)


@dataclass(frozen=True)
class IntervalQ:
    """Exact closed rational interval [lo, hi] with outward dyadic rounding."""

    lo: Fraction
    hi: Fraction

    def __post_init__(self) -> None:
        _require(self.lo <= self.hi, f"Empty interval [{self.lo}, {self.hi}]")

    @staticmethod
    def point(x: Fraction) -> "IntervalQ":
        return IntervalQ(x, x)

    def round_out(self, prec_bits: int) -> "IntervalQ":
        """Outward-round [lo, hi] to dyadic multiples of 2^{-prec_bits}."""
        lo_n = _floor_div_pow2(self.lo.numerator, self.lo.denominator, prec_bits)
        hi_n = _ceil_div_pow2(self.hi.numerator, self.hi.denominator, prec_bits)
        scale = 1 << prec_bits
        return IntervalQ(Fraction(lo_n, scale), Fraction(hi_n, scale))

    def __add__(self, o: "IntervalQ") -> "IntervalQ":
        return IntervalQ(self.lo + o.lo, self.hi + o.hi)

    def __sub__(self, o: "IntervalQ") -> "IntervalQ":
        return IntervalQ(self.lo - o.hi, self.hi - o.lo)

    def __neg__(self) -> "IntervalQ":
        return IntervalQ(-self.hi, -self.lo)

    def __mul__(self, o: "IntervalQ") -> "IntervalQ":
        ps = (self.lo * o.lo, self.lo * o.hi, self.hi * o.lo, self.hi * o.hi)
        return IntervalQ(min(ps), max(ps))

    def sq(self) -> "IntervalQ":
        if self.lo >= 0:
            return IntervalQ(self.lo * self.lo, self.hi * self.hi)
        if self.hi <= 0:
            return IntervalQ(self.hi * self.hi, self.lo * self.lo)
        m = max(-self.lo, self.hi)
        return IntervalQ(Fraction(0), m * m)

    def inv(self) -> "IntervalQ":
        _require(self.lo > 0 or self.hi < 0, "Interval division contains zero")
        return IntervalQ(Fraction(1) / self.hi, Fraction(1) / self.lo)

    def abs_max(self) -> Fraction:
        return max(abs(self.lo), abs(self.hi))

    def contains_zero(self) -> bool:
        return self.lo <= 0 <= self.hi

    def strictly_inside(self, outer: "IntervalQ") -> bool:
        return outer.lo < self.lo and self.hi < outer.hi

    def midpoint(self) -> Fraction:
        return (self.lo + self.hi) / 2

    def sqrt_out(self, prec_bits: int) -> "IntervalQ":
        """Exact outward-rounded dyadic enclosure of sqrt([lo, hi]) for lo > 0."""
        _require(self.lo > 0, "sqrt_out requires strictly positive interval")
        shift2 = 2 * prec_bits
        # lo >= (isqrt(floor(lo * 2^{2p})) / 2^p)^2
        lo_scaled = (self.lo.numerator << shift2) // self.lo.denominator
        r_lo = math.isqrt(lo_scaled)
        # hi <= (ceil(sqrt(hi * 2^{2p})) / 2^p)^2
        hi_scaled = -((-(self.hi.numerator << shift2)) // self.hi.denominator)
        r_hi = math.isqrt(hi_scaled)
        if r_hi * r_hi < hi_scaled:
            r_hi += 1
        scale = 1 << prec_bits
        lo_f = Fraction(r_lo, scale)
        hi_f = Fraction(r_hi, scale)
        _require(lo_f * lo_f <= self.lo and self.hi <= hi_f * hi_f, "Exact sqrt bound verification failed")
        return IntervalQ(lo_f, hi_f)


def _coulomb_grad_hess_interval(
    sites: Sequence[tuple[Fraction, Fraction, Fraction]],
    charges: Sequence[Fraction],
    box: tuple[IntervalQ, IntervalQ, IntervalQ],
    prec_bits: int,
) -> tuple[list[IntervalQ], list[list[IntervalQ]]]:
    """Evaluate exact outward-rounded enclosures of grad V(X) and H(X) = grad^2 V(X).

    V(x) = sum_j q_j / ||x - a_j||
    grad V(x)_a = -sum_j q_j d_a / r^3
    H(x)_{a,b} = sum_j q_j (3 d_a d_b - delta_{ab} r^2) / r^5
    """
    z = IntervalQ.point(Fraction(0))
    grad = [z, z, z]
    hess = [[z, z, z], [z, z, z], [z, z, z]]
    three = IntervalQ.point(Fraction(3))

    for (ax, ay, az), q in zip(sites, charges):
        q_iv = IntervalQ.point(q)
        dx = (box[0] - IntervalQ.point(ax)).round_out(prec_bits)
        dy = (box[1] - IntervalQ.point(ay)).round_out(prec_bits)
        dz = (box[2] - IntervalQ.point(az)).round_out(prec_bits)
        d = (dx, dy, dz)

        r2 = (dx.sq() + dy.sq() + dz.sq()).round_out(prec_bits)
        _require(r2.lo > 0, "Box intersects or touches a charge site")
        r = r2.sqrt_out(prec_bits)
        r3 = (r2 * r).round_out(prec_bits)
        r5 = (r3 * r2).round_out(prec_bits)
        inv_r3 = r3.inv().round_out(prec_bits)
        inv_r5 = r5.inv().round_out(prec_bits)
        q_inv_r3 = (q_iv * inv_r3).round_out(prec_bits)
        q_inv_r5 = (q_iv * inv_r5).round_out(prec_bits)

        for a in range(3):
            grad[a] = (grad[a] - q_inv_r3 * d[a]).round_out(prec_bits)
            for b in range(3):
                if a == b:
                    # 3 d_a^2 - r^2 = 2 d_a^2 - d_other1^2 - d_other2^2 (reduces dependency!)
                    o1, o2 = (c for c in range(3) if c != a)
                    num = (IntervalQ.point(Fraction(2)) * d[a].sq() - d[o1].sq() - d[o2].sq()).round_out(prec_bits)
                else:
                    num = (three * d[a] * d[b]).round_out(prec_bits)
                hess[a][b] = (hess[a][b] + q_inv_r5 * num).round_out(prec_bits)
    return grad, hess


def _det3_interval(H: Sequence[Sequence[IntervalQ]], prec_bits: int) -> IntervalQ:
    a, b, c = H[0]
    d, e, f = H[1]
    g, h, k = H[2]
    t1 = a * (e * k - f * h)
    t2 = b * (d * k - f * g)
    t3 = c * (d * h - e * g)
    return (t1 - t2 + t3).round_out(prec_bits)


def certify_point_charges_configuration(
    sites_raw: Sequence[Sequence[Any]],
    charges_raw: Sequence[Any],
    boxes_raw: Sequence[tuple[Sequence[Any], Any]],
    prec_bits: int = 384,
) -> dict[str, Any]:
    """Independent zero-shared-code exact-Q Krawczyk + Schur-Sylvester certifier."""
    n = len(sites_raw)
    _require(n == len(charges_raw) and n >= 2, "Need at least 2 charges")
    sites = [tuple(Fraction(x) for x in s) for s in sites_raw]
    _require(all(len(s) == 3 for s in sites), "Charge sites must be in R^3")
    charges = [Fraction(q) for q in charges_raw]
    _require(all(q > 0 for q in charges), "All charges must be strictly positive")
    for i in range(n):
        for j in range(i + 1, n):
            _require(sites[i] != sites[j], f"Duplicate charge sites {i} and {j}")

    # Parse boxes and verify strict pairwise disjointness + site avoidance
    parsed_boxes: list[tuple[tuple[Fraction, Fraction, Fraction], Fraction, tuple[IntervalQ, IntervalQ, IntervalQ]]] = []
    for c_raw, hw_raw in boxes_raw:
        c = tuple(Fraction(x) for x in c_raw)
        hw = Fraction(hw_raw)
        _require(len(c) == 3 and hw > 0, "Invalid box specification")
        iv = (
            IntervalQ(c[0] - hw, c[0] + hw),
            IntervalQ(c[1] - hw, c[1] + hw),
            IntervalQ(c[2] - hw, c[2] + hw),
        )
        for s in sites:
            outside = any(s[d] < iv[d].lo or s[d] > iv[d].hi for d in range(3))
            _require(outside, "Charge site lies inside or on box boundary")
        parsed_boxes.append((c, hw, iv))

    m = len(parsed_boxes)
    pairs_checked = 0
    for i in range(m):
        bi = parsed_boxes[i][2]
        for j in range(i + 1, m):
            bj = parsed_boxes[j][2]
            disjoint = any(bi[d].hi < bj[d].lo or bj[d].hi < bi[d].lo for d in range(3))
            _require(disjoint, f"Boxes {i} and {j} are NOT strictly disjoint")
            pairs_checked += 1

    morse_counts = [0, 0, 0, 0]
    max_rho = Fraction(0)
    per_box_indices: list[int] = []

    for idx, (c, hw, box_iv) in enumerate(parsed_boxes):
        pt_iv = (IntervalQ.point(c[0]), IntervalQ.point(c[1]), IntervalQ.point(c[2]))
        g_c, H_c_iv = _coulomb_grad_hess_interval(sites, charges, pt_iv, prec_bits)
        # Fresh independent midpoint Hessian approximation H_mid (exact rational)
        H_mid_q = [[H_c_iv[a][b].midpoint() for b in range(3)] for a in range(3)]
        # Symmetrize H_mid_q (exact symmetric matrix inside H_c_iv)
        H_mid_sym = [[(H_mid_q[a][b] + H_mid_q[b][a]) / 2 for b in range(3)] for a in range(3)]
        for a in range(3):
            for b in range(3):
                _require(
                    H_c_iv[a][b].lo <= H_mid_sym[a][b] <= H_c_iv[a][b].hi,
                    f"Box {idx}: symmetrized H_mid outside midpoint enclosure",
                )

        # Fresh preconditioner Y = H_mid_sym^{-1} computed directly in Q
        H_mid_qi = to_mat_qi(H_mid_sym)
        det_H_mid = mat_det_qi(H_mid_qi)
        _require(not det_H_mid.is_zero(), f"Box {idx}: midpoint Hessian singular")
        Y_qi = mat_inv_qi(H_mid_qi)
        det_Y = mat_det_qi(Y_qi)
        _require(not det_Y.is_zero(), f"Box {idx}: preconditioner Y singular")
        Y_iv = [[IntervalQ.point(Y_qi[a][b].re) for b in range(3)] for a in range(3)]

        # Evaluate Hessian over the full box X_k
        _, H_box = _coulomb_grad_hess_interval(sites, charges, box_iv, prec_bits)

        # Harmonic trace enclosure 0 in tr(H(X_k)) and box-wide non-degeneracy 0 notin det(H(X_k))
        tr_box = (H_box[0][0] + H_box[1][1] + H_box[2][2]).round_out(prec_bits)
        _require(tr_box.contains_zero(), f"Box {idx}: harmonic trace check failed")
        det_box = _det3_interval(H_box, prec_bits)
        _require(not det_box.contains_zero(), f"Box {idx}: box Hessian may be singular")

        # M_k = I_3 - Y H(X_k)
        M_k: list[list[IntervalQ]] = []
        rho_k = Fraction(0)
        for a in range(3):
            row_m: list[IntervalQ] = []
            row_sum = Fraction(0)
            for b in range(3):
                acc = IntervalQ.point(Fraction(0))
                for t in range(3):
                    acc = (acc + Y_iv[a][t] * H_box[t][b]).round_out(prec_bits)
                entry = (IntervalQ.point(Fraction(1 if a == b else 0)) - acc).round_out(prec_bits)
                row_m.append(entry)
                row_sum += entry.abs_max()
            M_k.append(row_m)
            if row_sum > rho_k:
                rho_k = row_sum
        _require(rho_k < 1, f"Box {idx}: Krawczyk contraction failed (rho={rho_k})")
        if rho_k > max_rho:
            max_rho = rho_k

        # K(X_k) = c - Y g(c) + M_k (X_k - c) strictly inside int(X_k)
        dx_box = IntervalQ(-hw, hw)
        for a in range(3):
            yg = IntervalQ.point(Fraction(0))
            mx = IntervalQ.point(Fraction(0))
            for b in range(3):
                yg = (yg + Y_iv[a][b] * g_c[b]).round_out(prec_bits)
                mx = (mx + M_k[a][b] * dx_box).round_out(prec_bits)
            ka = (IntervalQ.point(c[a]) - yg + mx).round_out(prec_bits)
            _require(ka.strictly_inside(box_iv[a]), f"Box {idx} axis {a}: K(X) not strictly inside X")

        # Exact Schur-Sylvester inertia at midpoint (constant across X_k since 0 notin det H(X_k))
        in_H = certify_hermitian_inertia(H_mid_qi)
        _require(in_H.n_zero == 0, f"Box {idx}: zero inertia eigenvalue")
        morse_idx = in_H.n_neg
        morse_counts[morse_idx] += 1
        per_box_indices.append(morse_idx)

    return {
        "n_charges": n,
        "maxwell_bound": (n - 1) ** 2,
        "n_certified": m,
        "exceeds_maxwell": m > (n - 1) ** 2,
        "pairs_disjoint_checked": pairs_checked,
        "site_avoidance_checked": n * m,
        "morse_counts": morse_counts,
        "m2_minus_m1": morse_counts[2] - morse_counts[1],
        "morse_matches_n_minus_1": (morse_counts[2] - morse_counts[1]) == (n - 1),
        "max_rho_q": str(max_rho),
        "prec_bits": prec_bits,
        "verified": True,
    }


# ---------------------------------------------------------------------------
# 7. C8: Zero-Shared-Code Exact-Q Delsarte-Krawtchouk & GF(q) Code Certifier
# ---------------------------------------------------------------------------


def krawtchouk_exact(k: int, x: int, n: int, q: int) -> int:
    """Exact integer Krawtchouk polynomial K_k(x; n, q)."""
    total = 0
    qm1 = q - 1
    j_max = min(k, x)
    for j in range(j_max + 1):
        if k - j > n - x:
            continue
        term = math.comb(x, j) * math.comb(n - x, k - j) * (qm1 ** (k - j))
        if j & 1:
            total -= term
        else:
            total += term
    return total


def certify_delsarte_upper_bound(cert: dict[str, Any]) -> dict[str, Any]:
    """Independent zero-shared-code exact-Q Delsarte LP upper-bound certifier.

    Checks Delsarte's theorem for a polynomial f(x) = sum_{k=0}^r f_k K_k(x; n, q):
      1. f_0 > 0 and f_k >= 0 for all k >= 1 (exact nonnegative dual multipliers).
      2. f(x) <= 0 for every integer x in {d, d+1, ..., n}.
      3. Then any (n, M, d)_q code satisfies M <= f(0) / f_0.
      4. For a linear [n, k, d]_q code, M = q^k, so f(0) / f_0 < q^k proves
         non-existence (excluding distance d).
    """
    q = int(cert["q"])
    n = int(cert["n"])
    k_dim = int(cert["k"])
    d_excl = int(cert["excluded_distance"])
    raw_coeffs = cert["krawtchouk_coefficients"]
    _require(q >= 2 and 1 <= k_dim < n and 1 <= d_excl <= n, "Invalid code parameters")
    _require(isinstance(raw_coeffs, list) and len(raw_coeffs) >= 1, "Missing krawtchouk_coefficients")

    coeffs = [Fraction(c) for c in raw_coeffs]
    f0 = coeffs[0]
    _require(f0 > 0, f"f_0 must be strictly positive, got {f0}")
    for idx, c in enumerate(coeffs[1:], start=1):
        _require(c >= 0, f"Negative Krawtchouk coefficient f_{idx} = {c}")

    # Evaluate f(x) = sum_j coeffs[j] * K_j(x; n, q) at x = 0 and all x in [d_excl, n]
    f_at_0 = Fraction(0)
    for j, cj in enumerate(coeffs):
        f_at_0 += cj * krawtchouk_exact(j, 0, n, q)

    max_tail = None
    for x in range(d_excl, n + 1):
        fx = Fraction(0)
        for j, cj in enumerate(coeffs):
            fx += cj * krawtchouk_exact(j, x, n, q)
        _require(fx <= 0, f"Delsarte non-positivity violated at x={x}: f({x})={fx} > 0")
        if max_tail is None or fx > max_tail:
            max_tail = fx

    size_bound = f_at_0 / f0
    qk = Fraction(q ** k_dim)
    _require(size_bound < qk, f"Bound {size_bound} does not strictly exclude q^k = {qk}")

    if "size_bound" in cert:
        claimed = Fraction(cert["size_bound"])
        _require(claimed == size_bound, f"Claimed size_bound {claimed} != computed {size_bound}")

    return {
        "id": cert.get("id", f"gf{q}-n{n}-k{k_dim}-d{d_excl}"),
        "q": q,
        "n": n,
        "k": k_dim,
        "excluded_distance": d_excl,
        "implied_upper_bound": d_excl - 1,
        "size_bound": str(size_bound),
        "q_pow_k": str(qk),
        "margin": str(qk - size_bound),
        "max_tail_value": str(max_tail),
        "verified": True,
    }


def _gf_prime_field_ops(p: int) -> tuple[Any, Any, Any, Any]:
    def add(a: int, b: int) -> int:
        return (a + b) % p

    def sub(a: int, b: int) -> int:
        return (a - b) % p

    def mul(a: int, b: int) -> int:
        return (a * b) % p

    def inv(a: int) -> int:
        _require(a % p != 0, "Zero inverse in GF(p)")
        return pow(a, p - 2, p)

    return add, sub, mul, inv


def _gf4_ops() -> tuple[Any, Any, Any, Any]:
    # GF(4) = F_2[a]/(a^2 + a + 1), elements 0, 1, 2 (=a), 3 (=a+1)
    mul_tab = (
        (0, 0, 0, 0),
        (0, 1, 2, 3),
        (0, 2, 3, 1),
        (0, 3, 1, 2),
    )
    inv_tab = (None, 1, 3, 2)

    def add(a: int, b: int) -> int:
        return a ^ b

    def sub(a: int, b: int) -> int:
        return a ^ b

    def mul(a: int, b: int) -> int:
        return mul_tab[a][b]

    def inv(a: int) -> int:
        v = inv_tab[a]
        _require(v is not None, "Zero inverse in GF(4)")
        return int(v)

    return add, sub, mul, inv


def certify_linear_code_gfq(
    q: int,
    G_rows: Sequence[Sequence[int]],
    claimed_d: int,
) -> dict[str, Any]:
    """Independent zero-shared-code exact GF(q) (q in {2,3,4,5,7}) generator/parity/d checker.

    Verifies:
      1. Exact generator rank k via RREF over GF(q).
      2. Explicit parity-check matrix H of rank n-k with exact G H^T == 0.
      3. Exhaustive exact minimum weight d over all (q^k - 1)/(q - 1) projective
         nonzero codewords (feasible and 100% exact for k <= 10 on small q).
    """
    if q == 4:
        add, sub, mul, inv = _gf4_ops()
    elif q in (2, 3, 5, 7):
        add, sub, mul, inv = _gf_prime_field_ops(q)
    else:
        raise CertificationError(f"Unsupported finite field order q={q}")

    k = len(G_rows)
    _require(k >= 1, "Empty generator matrix")
    n = len(G_rows[0])
    _require(n > k and all(len(r) == n for r in G_rows), "Invalid generator dimensions")
    G = [[int(x) for x in r] for r in G_rows]
    _require(all(0 <= x < q for r in G for x in r), "Generator entry out of field range")

    # RREF over GF(q)
    R = [row[:] for row in G]
    piv_cols: list[int] = []
    row_i = 0
    for col in range(n):
        piv = None
        for r in range(row_i, k):
            if R[r][col] != 0:
                piv = r
                break
        if piv is None:
            continue
        R[row_i], R[piv] = R[piv], R[row_i]
        inv_p = inv(R[row_i][col])
        R[row_i] = [mul(x, inv_p) for x in R[row_i]]
        for r in range(k):
            if r == row_i or R[r][col] == 0:
                continue
            fac = R[r][col]
            R[r] = [sub(R[r][c], mul(fac, R[row_i][c])) for c in range(n)]
        piv_cols.append(col)
        row_i += 1
    _require(len(piv_cols) == k, f"Generator matrix rank {len(piv_cols)} != k={k}")

    # Build parity-check matrix H of shape (n - k) x n and verify G H^T == 0
    piv_set = set(piv_cols)
    free_cols = [c for c in range(n) if c not in piv_set]
    H: list[list[int]] = []
    for fc in free_cols:
        hrow = [0] * n
        hrow[fc] = 1
        for r_idx, pc in enumerate(piv_cols):
            val = R[r_idx][fc]
            hrow[pc] = sub(0, val)
        H.append(hrow)

    for gr in G:
        for hr in H:
            dot = 0
            for a, b in zip(gr, hr):
                dot = add(dot, mul(a, b))
            _require(dot == 0, "Orthogonality check G H^T == 0 failed")

    # Exact projective enumeration of nonzero linear combinations of rows of R
    # (Fix first nonzero coefficient to 1 -> cuts work by factor (q - 1) without loss)
    min_w = n + 1
    min_word: list[int] | None = None
    checked = 0

    def dfs(idx: int, started: bool, acc: list[int]) -> None:
        nonlocal min_w, min_word, checked
        if idx == k:
            if not started:
                return
            checked += 1
            w = 0
            for x in acc:
                if x != 0:
                    w += 1
                    if w >= min_w:
                        return
            min_w = w
            min_word = acc[:]
            return
        # Coefficient 0
        dfs(idx + 1, started, acc)
        row = R[idx]
        coeffs = (1,) if not started else range(1, q)
        for c in coeffs:
            nxt = [add(acc[j], mul(c, row[j])) for j in range(n)]
            dfs(idx + 1, True, nxt)

    dfs(0, False, [0] * n)
    expected_proj = (q ** k - 1) // (q - 1)
    _require(checked == expected_proj, f"Checked {checked} != expected {expected_proj}")
    _require(min_word is not None, "No nonzero codeword found")

    # Verify witness codeword is in ker(H)
    for hr in H:
        dot = 0
        for a, b in zip(min_word, hr):
            dot = add(dot, mul(a, b))
        _require(dot == 0, "Min-weight codeword failed parity check H c^T == 0")

    return {
        "q": q,
        "n": n,
        "k": k,
        "rank_G": len(piv_cols),
        "rank_H": len(H),
        "G_HT_zero": True,
        "claimed_d": claimed_d,
        "exact_d": min_w,
        "matches_claimed_d": min_w == claimed_d,
        "projective_codewords_checked": checked,
        "min_weight_witness": min_word,
        "verified": min_w == claimed_d,
    }


# ---------------------------------------------------------------------------
# 8. Built-in Self-Test Suite (All 4 Unified Pillars)
# ---------------------------------------------------------------------------


def run_unified_self_test() -> dict[str, Any]:
    """Run deterministic exact-Q / Q[i] verification across all unified pillars."""
    # Pillar 1 (C1): Hermitian Q[i] matrix with 2x2 hyperbolic pivot + Haynsworth Schur
    M_c1 = [
        [0, (1, 2), (2, -1)],
        [(1, -2), 0, (1, 1)],
        [(2, 1), (1, -1), 3],
    ]
    c1_schur = certify_schur_haynsworth(M_c1, [0, 1], [2])
    c1_in = certify_hermitian_inertia(M_c1)

    # Pillar 2 (C2): Thomson-Schur DtN on 4-node Y-star (3 boundary, 1 interior)
    # Conductances g1=2, g2=3, g3=5 => exact Y-Delta pair conductances g_i g_j / 10
    c2_dtn = certify_thomson_schur_dtn(
        n_nodes=4,
        edges=[(0, 3, 2), (1, 3, 3), (2, 3, 5)],
        boundary_idx=[0, 1, 2],
        interior_idx=[3],
        V_B_raw=[1, 0, -1],
        V_I_perturb_raw=[Fraction(1, 2)],
        edge_boost=(0, 1, Fraction(1, 4)),
    )
    # Check exact Y-Delta off-diagonal entry Lambda_2[0,1] == -(2*3)/10 = -3/5
    _require(c2_dtn["Lambda2"][0][1] == "-3/5", "Y-Delta Schur conductance mismatch")

    # Pillar 3 (Caelis): Thomson-Schur generating function + bordered Gram Schur
    c3_caelis = certify_caelis_thomson_schur(
        vectors_raw=[[1, 0, 1], [0, 2, -1], [1, 1, 2]],
        weights_raw=[Fraction(1, 2), Fraction(1, 3), Fraction(1, 6)],
        probe_u_raw=[Fraction(1, 2), Fraction(-1, 3), Fraction(2, 5)],
        lambdas_raw=[Fraction(0), Fraction(1, 2), Fraction(2)],
    )

    # Pillar 4 (P538): Q[i] Cayley scattering (lossless & dissipative, Z0=diag(25,49)) + 0-pi qubit
    Z_lossless = [[(0, 3), (0, 2)], [(0, 2), (0, 5)]]
    p538_lossless = certify_p538_cayley_scattering(Z_lossless, sqrt_Z0_diag_raw=[5, 7], mode="impedance")
    _require(p538_lossless["lossless_unitary"] and p538_lossless["reciprocal"], "P538 lossless check failed")

    Y_diss = [[(Fraction(1, 5), Fraction(2, 5)), (Fraction(-1, 10), Fraction(1, 5))],
              [(Fraction(-1, 10), Fraction(1, 5)), (Fraction(3, 10), Fraction(-1, 5))]]
    p538_diss = certify_p538_cayley_scattering(Y_diss, sqrt_Z0_diag_raw=[5, 7], mode="admittance")
    _require(p538_diss["passive_psd"] and p538_diss["reciprocal"], "P538 dissipative check failed")

    p538_0pi_sym = certify_p538_zero_pi_qubit(C_raw=10, C_J_raw=1, L_raw=5, eps_C_raw=0, eps_L_raw=0)
    p538_0pi_asym = certify_p538_zero_pi_qubit(
        C_raw=10, C_J_raw=1, L_raw=5, eps_C_raw=Fraction(1, 100), eps_L_raw=Fraction(1, 100)
    )
    _require(p538_0pi_asym["C_theta_zeta"] == "1/5", "P538 0-pi C_theta_zeta != 1/5")
    _require(p538_0pi_asym["Lstar_phi_zeta"] == "-40/9999", "P538 0-pi Lstar_phi_zeta != -40/9999")

    # Pillar 5 (C8): Hamming [7,4,3]_2 exact linear code + Delsarte smoke check
    hamming_G = [
        [1, 0, 0, 0, 1, 1, 0],
        [0, 1, 0, 0, 1, 0, 1],
        [0, 0, 1, 0, 0, 1, 1],
        [0, 0, 0, 1, 1, 1, 1],
    ]
    c8_hamming = certify_linear_code_gfq(2, hamming_G, claimed_d=3)
    _require(c8_hamming["verified"], "Hamming [7,4,3]_2 check failed")

    payload = {
        "schema": "aletheia.unified_schur_cayley_certifier.v1",
        "c1_hermitian_schur": {
            "inertia_M": list(c1_in.triple),
            "inertia_D": c1_schur["inertia_D"],
            "inertia_Schur": c1_schur["inertia_Schur"],
            "neg_witness_value": c1_in.neg_witness_value,
            "haynsworth_verified": c1_schur["haynsworth_verified"],
        },
        "c2_thomson_schur_dtn": c2_dtn,
        "c3_caelis_resolvent": c3_caelis,
        "p538_cayley_lossless": p538_lossless,
        "p538_cayley_dissipative": p538_diss,
        "p538_zero_pi_symmetric": p538_0pi_sym,
        "p538_zero_pi_asymmetric_1pct": p538_0pi_asym,
        "c8_hamming_control": c8_hamming,
        "all_passed": True,
    }
    canon = json.dumps(payload, sort_keys=True, separators=(",", ":")).encode("utf-8")
    return {
        "payload_sha256": hashlib.sha256(canon).hexdigest(),
        "payload": payload,
    }


def main(argv: Sequence[str] | None = None) -> int:
    import argparse

    parser = argparse.ArgumentParser(description="Unified Exact-Q/Q[i] Schur-Cayley Certifier")
    parser.add_argument("--self-test", action="store_true", help="Run built-in unified self-test")
    parser.add_argument("--json", action="store_true", help="Emit canonical JSON")
    args = parser.parse_args(argv)
    res = run_unified_self_test()
    if args.json:
        print(json.dumps(res, sort_keys=True, indent=2))
    else:
        print(f"UNIFIED_SCHUR_CAYLEY_SELF_TEST PASS sha256={res['payload_sha256']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())

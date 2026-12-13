# Independent Dual-Engine Verification of the $n=8$ ($51 > 49$) Maxwell Counterexample

The `n8-abk-milnor8-flat` configuration in `studies/audit121dr2-pure-q-krawczyk-n6-n7-n8/point_charges_n7_n8_certificate.json` previously rested on a single in-house oracle (`point_charges_n7_n8_oracle.py`), while root `certificates/` stops at `n=7` because `verify_arb.py` runs global completeness bisection at 53-bit float midpoints. This study re-verifies all 127 equilibria (`n=2: 1`, `n=6: 31 > 25`, `n=7: 44 > 36`, `n=8: 51 > 49`) from scratch with zero shared code across two independent engines:

1. **Exact-$\mathbb{Q}$ 384-Bit Outward-Rounded Interval Krawczyk + Schur–Haynsworth–Sylvester Inertia (`schur_cayley_certifier.py`):** pure Python stdlib (`fractions.Fraction` + exact `math.isqrt` bounds, zero floats, zero bare `assert`s). For every box $X_k = c_k + [-h_k, h_k]^3$, it verifies strict pairwise box disjointness (`1,275/1,275` for $n=8$), strict site avoidance (`408/408`), freshly computes $H_{\mathrm{mid}}$ and $Y_k = H_{\mathrm{mid}}^{-1}$ with $\det(Y_k) \ne 0$, certifies $\rho_k = \|I_3 - Y_k H(X_k)\|_\infty < 1$ and $K(X_k) \subset \operatorname{int}(X_k)$, verifies harmonicity $0 \in \operatorname{tr}(H(X_k))$ and box-wide non-degeneracy $0 \notin \det(H(X_k))$, and computes exact Morse index via Bunch–Kaufman congruence $P H_{\mathrm{mid}} P^\top = L D L^\top$.
2. **External Third-Party Interval Cross-Check (`--with-flint` / `--with-mpmath`):** independently replays every Krawczyk contraction, strict interior inclusion, harmonic trace, and non-degeneracy check using `python-flint` `arb` balls (`prec=384`, run live in CI) and `mpmath.iv` (`dps=120`, verified locally with matching Morse counts `(0, 22, 29, 0)` and $\max_k \rho_k \le 6.9832 \times 10^{-12}$ on `n=8`).

## Verified Results

| Configuration | $n$ | Maxwell $(n-1)^2$ | Certified Equilibria | Morse $(m_0, m_1, m_2, m_3)$ | $m_2 - m_1$ | Pairwise Disjoint | Exact-$\mathbb{Q}$ 384b | External Interval |
|---|---:|---:|---:|---|---:|---:|:---:|:---:|
| `n2-analytic-control` | 2 | 1 | **1** | `(0, 0, 1, 0)` | `1` | `0/0` | `PASS` | `PASS` |
| `n6-abk-milnor8-flat` | 6 | 25 | **31** | `(0, 13, 18, 0)` | `5` | `465/465` | `PASS` | `PASS` |
| `n7-abk-second-pair` | 7 | 36 | **44** | `(0, 19, 25, 0)` | `6` | `946/946` | `PASS` | `PASS` |
| `n8-abk-milnor8-flat` | 8 | 49 | **51** | `(0, 22, 29, 0)` | `7` | `1,275/1,275` | `PASS` | `PASS` |

## Honest Scope and Priority (`N1`)

- **What this certifies:** Exact mathematical lower bounds $N_{\mathrm{eq}}(C_6^{\mathrm{flat}}) \ge 31 > 25$, $N_{\mathrm{eq}}(C_7) \ge 44 > 36$, and $N_{\mathrm{eq}}(C_8^{\mathrm{flat}}) \ge 51 > 49 = (8-1)^2$. Because Maxwell's conjecture is an upper bound $N_{\mathrm{eq}} \le (n-1)^2$, proving $51$ pairwise-disjoint non-degenerate zeros suffices to refute it at $n=8$.
- **What this does not certify:** Global branch-and-bound completeness over $\mathbb{R}^3 \setminus \{a_j\}$ (i.e., $N_{\mathrm{eq}} \ge 51$, not $= 51$, even though $m_2 - m_1 = 29 - 22 = 7 = n - 1$ matches a generic complete set).
- **Prior art:** Philip Arathoon, Gavin Ball, and Matthew D. Kvalheim (ABK, Jul 2026, `arXiv:2607.27197`) refuted Maxwell's conjecture via nested axial pairs, and Shiva Kintali (Aug 2026) first constructed $n=4 \to 11 > 9$ and $n=8 \to N \ge 51 > 49$. This is an independent exact-rational re-certification (`N1`).

## Replay

```bash
python3 -I -B studies/independent-schur-krawczyk-audit/verify_point_charges_independent.py
python3 -I -O -B studies/independent-schur-krawczyk-audit/test_independent_audit.py
python3 -I -B studies/independent-schur-krawczyk-audit/verify_point_charges_independent.py --with-flint
```

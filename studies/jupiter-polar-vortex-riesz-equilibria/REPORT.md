# NASA Juno JIRAM PJ4 Circumpolar Vortex Polygons vs. Spherical Riesz/Fekete Equilibria

This study tests the geometric equilibrium structure of Jupiter's North (`8+1` octagon) and South (`5+1` pentagon) circumpolar cyclone crystals observed by NASA's **Juno JIRAM** instrument during perijove pass **PJ4** (`Zenodo 22943111`, `CC-BY-4.0`) against spherical $1/r$ Riesz ($E_1$) / Thomson potentials, pure-$\mathbb{Q}$ $S^2(\mathbb{Q})$ ring-symmetry invariants, and polyhedral Euler topology.

## 1. Key Measurements & Physical Boundary

| Pole & Crystal | Observed $E_1 = \sum_{i<j} 1/d_{ij}$ | Swath Null Mean & $p$ (`PCG64` Ref) | Optimal Matched-Ring $E_1$ | Matched-Ring Null & $p$ | Unconstrained `[80°, 90°]` Cap Boundary |
|---|---:|---|---|---|---:|
| **North `8+1` (`n = 9`)** | **`323.219`** | `562.829` (`p = 0.0010`) | `260.083` | `1064.269` (`p = 0.0010`) | `p = 0.0589` (`> 0.05`) |
| **South `5+1` (`n = 6`)** | **`115.570`** | `190.579` (`p = 0.0260`) | `105.233` | `368.535` (`p = 0.0010`) | `p = 0.1538` (`> 0.05`) |

- **Deterministic Stdlib Replay (`MT19937` seed `20261128`, `N = 1000`):** Recomputes exact observed `E_1` (`323.219489` North, `115.569902` South), exact matched-ring crystals (`260.082859`, `105.233283`), exact JIRAM swath nulls (`4,077` North / `4,121` South points), matched-ring azimuth nulls, and unconstrained `[80°, 90°]` polar-cap nulls offline with zero third-party dependencies.
- **Honest Physical Boundary:** Unconstrained static 3D $1/r$ Coulomb/Thomson repulsion pushes free charges out to the `80°` cap perimeter, explaining why unconstrained `[80°, 90°]` cap nulls yield non-significant `p > 0.05`. By contrast, conditioning on the observed PJ4 swath or the `~83.5°` potential-vorticity ring colatitude reveals strong mutual repulsion and energy minimization driven by **rotating 2D Euler logarithmic point-vortex shielding** rather than unconstrained 3D electrostatics.

## 2. Pure-$\mathbb{Z}/\mathbb{Q}$ (`0`-Float) Invariants

1. **Polyhedral Euler Characteristic ($V - E + F = 2$):** Verified in exact $\mathbb{Z}$ for `Juno_North_8p1_Octagonal_Dipyramid` (`V=10, E=24, F=16`), `Juno_South_5p1_Pentagonal_Dipyramid` (`V=7, E=15, F=10`), and the general $n$-gonal dipyramid family $n \in \{3..10\}$ ($V=n+2, E=3n, F=2n$, handshake $2E = 6n = 3F$).
2. **Ring-Centroid Chord-Maximization Theorem over $\mathbb{Q}$:** For any $n$ points on a fixed-latitude ring of radius $r \in \mathbb{Q}_{>0}$, $\sum_{1\le i<j\le n}\|p_i-p_j\|^2 = n^2 r^2 - \|\sum_i p_i^\perp\|^2 \le n^2 r^2$ with exact equality iff the centroid vanishes; demonstrated on an exact $S^2(\mathbb{Q})$ $D_4$-invariant `8+1` polar-cap crystal and unbalanced tamper controls.
3. **Pure-$\mathbb{Q}$ Interval Certification of Observed PJ4 $E_1$:** Pure-rational Taylor + Lagrange remainder + integer `isqrt` brackets independently certify `E_1(North 8+1) in [323.219489, 323.219490]` and `E_1(South 5+1) in [115.569901, 115.569902]` with zero IEEE-754 floats.

## 3. Reproduction

```bash
python3 -I -B studies/jupiter-polar-vortex-riesz-equilibria/test_juno_polar_vortex_riesz_r5.py
python3 -I -O -B studies/jupiter-polar-vortex-riesz-equilibria/test_juno_polar_vortex_riesz_r5.py
python3 -I -B -W error studies/jupiter-polar-vortex-riesz-equilibria/test_juno_polar_vortex_riesz_r5.py
python3 -I -B studies/jupiter-polar-vortex-riesz-equilibria/verify_juno_riesz.py --check studies/jupiter-polar-vortex-riesz-equilibria/juno_polar_vortex_riesz_certificate.json
```

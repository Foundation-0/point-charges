# Four positive charges, exactly eleven equilibria

The question left by eleven local certificates is whether anything else balances. A twelfth point could be degenerate. Even the right index sum would miss an extra pair of saddles with opposite signs.

For `n4_eleven_short` the answer is **exactly eleven, all non-degenerate**. The [octree](eleven.oct) covers the whole cube $[-1,1]^3$. Of its 22,961 leaves, 21,556 have a strict field projection, 1,394 lie in charge shields and 11 lie in cubes on which a contraction proves uniqueness. There are no unresolved boxes. The [argument](proof.md) also excludes everything outside the cube.

The inputs are the four sites, the weights $(3339/12500,2801/10000,1,13137/50000)$ and eleven centres in [Points.lean](https://github.com/Foundation-0/f0/blob/47a4ec3fa7be530eaace710c0254bdc5f1ec6c8e/org/research/2026-12/maxwell-four-lean/lean/Mw4/Points.lean). The [source note](https://github.com/Foundation-0/f0/blob/47a4ec3fa7be530eaace710c0254bdc5f1ec6c8e/org/research/2026-12/maxwell-four-lean/README.md) records the earlier local proof and prior work. Only the rational data enter this calculation. Both implementations recheck the balls of radius $10^{-6}$.

## Which index?

Write $V=\sum q_k/|x-a_k|$. The outward electric field is $E=-\nabla V$. In centre order, the Morse indices for **$-V$** are
`1 1 2 2 1 1 1 1 2 1 2`. Thus $DE$ has two positive eigenvalues and one negative at seven points, and the reverse at four. Their signed sum is $4-7=-3$, as the four charges each contribute $+1$ to degree one at infinity. For the **positive** Coulomb potential the indices interchange and the sum is $+3$.

## How far do the eleven persist?

Keep the sites fixed and put $q(t)=(1-t)q+t(1,1,1,1)$. The second octree checks the **continuous** interval $[-11/10^6,1]$ for singular equilibria. It takes 132,945 nodes to reduce the question to four small regions. [Local continuation](folds.py) proves one ordinary fold in each. The rational endpoints below enclose the critical parameters.

| Lower endpoint | Upper endpoint | Count as $t$ increases |
|---:|---:|---:|
| −0.00001073955591873921 | −0.00001073955591873521 | 9 → 11 |
| 0.00004374804304057135 | 0.00004374804304057535 | 11 → 9 |
| 0.00004679006678189756 | 0.00004679006678190156 | 9 → 7 |
| 0.00004679301991090511 | 0.00004679301991090911 | 7 → 5 |

The symmetric stability radius in this parameter is between $1073955591873521/10^{20}$ and $1073955591873921/10^{20}$. The lower bound is a usable rational margin. The exact threshold is specified by a unique fold, with no assumption that it is rational. These bounds concern this one line in charge space.

Six separate global counts check the transitions. The interval with seven equilibria is so narrow that a uniform sweep in steps of $10^{-6}$ misses it entirely.

| $t$ | Equilibria | Index 1 | Index 2 | Octree nodes |
|---:|---:|---:|---:|---:|
| $-11/10^6$ | 9 | 6 | 3 | 26,361 |
| 0 | 11 | 7 | 4 | 26,241 |
| $44/10^6$ | 9 | 6 | 3 | 26,505 |
| $46791/10^9$ | 7 | 5 | 2 | 27,977 |
| $50/10^6$ | 5 | 4 | 1 | 24,465 |
| 1 | 5 | 4 | 1 | 16,937 |

Equal charges on these sites leave five saddles. Moving the sites as well, to the vertices of a **regular** tetrahedron, leaves just the centre. Its Hessian vanishes, so the non-degenerate Morse classification no longer applies.

## Where binary64 loses the sign

Near centre 10, two points $2\cdot10^{-24}$ apart have $E_x<-3\cdot10^{-25}$ and $E_x>3\cdot10^{-25}$. They round to the same binary64 triple. Summing the four contributions in input order gives zero for that component both times. The [certificate](certificate.json) gives both triples as fractions. A component test alone cannot certify a root.

Moving $10^{-155}$ to the right of site four gives $E_x>2^{1024}$. Rounding the coordinates first lands on the charge. Even retaining the offset separately, cubing it in binary64 gives zero. Only the demonstration in `traps()` uses floating point.

## Replay

From this directory, with Python 3.10 or later, GCC or Clang with `__int128`, and Lean 4.36.0 via the local toolchain pin, run

```sh
./verify.sh
```

For just the original configuration the C replay needs neither Python nor Lean.

```sh
bin=$(mktemp)
cc -std=c11 -O3 -Wall -Wextra -Werror src/maxwell_n4_exclusion_cert.c -o "$bin"
"$bin" --tree < eleven.oct
"$bin" --benchmark
rm -f -- "$bin"
```

* [cover.py](cover.py) regenerates the fixed and continuous covers and [certificate.json](certificate.json). Run `python3 -I -B cover.py --tree` to regenerate the original octree.
* [checks.py](checks.py) and [the C verifier](src/maxwell_n4_exclusion_cert.c) produce byte-identical JSON on the original case. The C [tree reader](src/replay.h) recomputes every projection with directed integer intervals. The full parameter sweep runs in Python.
* The script compares three isolated Python modes and both optimised and address/undefined-behaviour sanitised C builds. It checks 219 corrupted local witnesses, 30 invalid trees and 16 displaced fold charts. The benchmark counts prepared predicates and separately reports directional boxes per second. It excludes construction and tree traversal.
* [Lean](lean/MaxwellN4GlobalExclusion.lean) checks 16 public theorems without axioms, including the inverse fifth power bracket, Taylor inequality, conditional octree coverage and index arithmetic. The script runs `leanchecker --fresh MaxwellN4GlobalExclusion`. The concrete tree, the real analysis in [the proof](proof.md) and the continuation calculation remain outside Lean.

The result is an exact count for one configuration and a count along one perturbation. It gives no upper bound over all four-charge configurations.

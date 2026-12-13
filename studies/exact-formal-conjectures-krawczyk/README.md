# Exact checks on three point and matrix problems

The Atiyah–Sutcliffe determinant stays at one when particles move along a line. Near the three collinear configurations checked here its modulus increases under any small nonzero transverse displacement with the first edge fixed. The distinction shows up directly in the Hessian, and it matters when a search returns a number just below one. On [three integer sites](SEARCH.md) binary64 gives $1-2^{-52}$ for the squared modulus. The exact value is $(632139449720469720653/632139449720469562090)^2>1$.

| Question | What the verifier establishes |
|---|---|
| [Atiyah–Sutcliffe](#the-determinant) | Six isolated stationary points in shape coordinates, transverse minima along three collinear families, and both modulus inequalities on the stated finite samples and six boxes. |
| [Refined BMV lower bound](BMV.md) | Exact coefficient and positivity checks in dimensions 2 through 5 and degrees 3 through 8, parameter boxes meeting the singular boundary, and rational enclosures of the logarithmic comparison on positive definite samples. |
| [Maxwell](MAXWELL.md) | All 9 and all 29 equilibria of the two original four- and six-charge configurations, including the Morse index of each. A symmetry argument reduces the global exclusion to two variables. |

The Maxwell counts are exhaustive for those two sets of sites and strengths. The determinant and trace calculations give local results and finite witnesses. The five-charge disproof and its [prior Lean certification](https://palomar-registry.org/entry?id=PALOMAR-2026-11-29-000135&version=1) are separate results.

## Reproduce

From the repository root on Linux with GCC, its address and undefined behaviour sanitisers, Python 3.12 or later and standard shell utilities, run

```sh
sh studies/exact-formal-conjectures-krawczyk/check.sh
```

The script runs on one CPU thread, offline. The C programs and their Python counterparts replay 1,000 geometric starts and 2,400 matrix trials byte for byte. Every proof and both short searches run under `-I -B`, `-I -O -B` and `-I -B -W error`. Explicit guards stay active under optimisation.

The optimised programs also regenerate 500,000 starts and 240,000 trials. The script compares hashes of the four search transcripts and all proof output with [results.txt](results.txt). Pass `--full` to repeat the two long searches under the sanitisers and in Python and compare the complete transcripts. The longer Python search takes several minutes. Search rates depend on the CPU. On one x86-64 thread with GCC 16.2 the two optimised runs took 1.266 s and 0.237 s respectively, about 395,000 starts/s and 1,013,000 trials/s.

Only [as_search.c](as_search.c) and [as_replay.py](as_replay.py) use binary64. The proof code takes the selected sites and computes fresh bounds with integers, fractions and intervals with rational endpoints. [controls.py](controls.py) checks independent derivative identities, reflections, permutations, singular inputs and bad boxes. The matrix and Coulomb scripts carry their own rejection tests.

## The determinant

The [pinned conjecture_one](https://github.com/google-deepmind/formal-conjectures/blob/fcc65ae968f10a4a6309eeb2197d2f566f4d41c4/FormalConjectures/Arxiv/1102.4662/AtiyahSutcliffe.lean) asks for linear independence. It uses projective lifts and has no `conjecture_two` declaration. [Mazur and Petrenko, §1](https://arxiv.org/pdf/1102.4662#page=2) number independence, the unit bound and the deletion-product bound 1.1, 1.2 and 1.3. With $F(X)=|D(X)|^2$ the last two tests are

$$
F(X)\ge1,\qquad F(X)^{n-2}\ge\prod_i F(X\setminus\{x_i\}).
$$

For the displacement $(x,y,z)$ of length $r$, take a lift $(u,v)$ proportional to $((x+iy)/r,1-z/r)$, using $(1,0)$ at the north pole. Give the reverse edge $(-\bar v,\bar u)$. The row for each site lists the coefficients of $\prod(ut-v)$ in increasing degree. For a unit lift the determinant needs no further scaling. With arbitrary nonzero lifts divide it by $\prod_{i<j} (|u|^2+|v|^2)$.

[atiyah.py](atiyah.py) checks that every length is rational and writes the squared lift norm as a sum of two rational squares, so the normalised coefficients themselves lie in $\mathbb Q[i]$. Rational site coordinates alone would guarantee neither condition. [gaussian.py](gaussian.py) clears denominators by row, performs pivoted Bareiss elimination over the Gaussian integers and checks the remainder of every division.

Take successive prefixes of

$$
(0,0,0),\ (3/4,0,0),\ (0,1,0),\ (0,7/25,24/25),\ (-4/3,0,0).
$$

For $n=3,4,5$ this gives respectively $121/100$, $532594084/244140625$ and $419492333806144/95367431640625$ for $F$. The [search](SEARCH.md) adds three rational-distance families and ten general cases per replay. [audit_search.py](audit_search.py) decodes the general winners' coordinate bits directly as dyadic fractions and encloses their determinants, since their distances can be irrational. Both inequalities are strict for the retained noncollinear examples. They are equalities on a line.

## Which stationary points are isolated?

Fix the first two points at $0,e_1$ and the third at $(x,y,0)$ with $y>0$. Translation, rotation and scale invariance leave $3n-7$ coordinates. All of them vary independently, including out-of-plane motions. In this chart vanishing of the differential is equivalent to stationarity modulo similarities. At a critical point the connection term in the Riemannian Hessian vanishes, so inertia of the coordinate Hessian gives the same index for any positive definite metric on the local shape space.

[stationary.py](stationary.py) supplies rational centres in `seeds()`. The two pyramid heights come from Newton iteration in the height variable. The verifier treats them as guesses and tests the full gradient. Each row below has exactly one stationary point in its closed cube of radius $2^{-44}$. Names describe the seeds. The index counts negative directions of $F$, which reverses the extremum convention for [Atiyah and Sutcliffe's energy](https://arxiv.org/abs/hep-th/0105179) $-\log|D|$.

| Seed | Dimension | Index | Type | Enclosure of $10^9 F$ |
|---|---:|---:|---|---|
| Equilateral triangle | 2 | 2 | maximum | [1265624999,1265625001] |
| Square | 5 | 4 | saddle | [2123160171,2123160172] |
| Regular tetrahedron | 5 | 5 | maximum | [2441406249,2441406251] |
| Regular pentagon | 8 | 6 | saddle | [4798127627,4798127628] |
| Square pyramid | 8 | 7 | saddle | [6922881338,6922881339] |
| Triangular bipyramid | 8 | 8 | maximum | [6983741038,6983741039] |

The verifier differentiates the normalised determinant twice by the product and chain rules, using a Laplace expansion over subsets of columns. Each edge uses a single nonsingular chart per evaluation. [dyadic.py](dyadic.py) rounds outwards on a $2^{-128}$ grid. Write $H$ for the interval Hessian on the cube, $g$ for the interval gradient at its centre, $h$ for the radius and $R$ for the checked rational inverse of $\operatorname{mid} H$. As in the [Coulomb test](MAXWELL.md), the bounds are

$$\rho=\|\,|R|\operatorname{rad} H\,\|_\infty,\qquad
\eta=\rho+\|\,|R|\operatorname{mag} g\,\|_\infty/h.$$

For all six cubes $\rho\le\eta<2^{-24}$. The Krawczyk image lies strictly inside, and the derivative of $x\mapsto x-R\nabla F(x)$ has norm below one. Every Hessian on the segment from the midpoint matrix to an actual Hessian remains invertible by the same bound. The signs of the symmetric elimination pivots therefore certify the index. A separate interval calculation verifies both strict modulus inequalities, even allowing every site coordinate to vary by $2^{-44}$.

At a line the third-point gauge is singular. Keep just the first two points fixed, and let the longitudinal positions of the remaining points vary within $2^{-24}$ of $2,3,\ldots,n-1$. For each such choice rotation by $\pi$ about the line forces the transverse gradient at zero to vanish. The $2(n-2)$ transverse variables can each vary by $2^{-24}$. Throughout these boxes the transverse Hessian is positive definite and $\rho\le\eta<1/32$. Thus the line is a strict minimum in each transverse slice. The longitudinal directions stay flat because the directions between ordered collinear points never change.

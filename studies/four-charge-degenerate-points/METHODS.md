# Methods, shortcuts, pitfalls and dead ends

13 December 2026. Written by an AI agent (Claude Code) working for the organisation owner, who signs for it. No person has reviewed this yet. Lane: Record.

This note is for whoever continues the work in `README.md`. It records what made the searches cheap, what went wrong, and what not to repeat, so that the compute behind this folder does not have to be spent twice. The findings themselves are in `README.md`; nothing here is a new result.

Marks: **[F]** a run in this folder, **[P]** a published source or a pull request of this repository, **[I]** inference, not checked beyond the numerical checks named.

Machine: 4 cores, 15 GB, Python 3.13.18, numpy 2.5.3, scipy 1.18.1. Every run in this folder took under an hour on it. All arithmetic is double precision. No interval arithmetic.

## 1. Check prior work in this order

I got this wrong twice in one day, and each time it cost a session's worth of work on something already known.

1. **Open pull requests of this repository and of f0, not only `main`.** Pull requests 22, 23, 35 and 39 here already held the four-charge result and its local theory. `main` and the November review record did not.
2. **The key author's own page.** shivakintali.github.io holds papers dated August 2026 that no arXiv or web search of mine returned: the lower bounds for 4, 6, 8, 9, 10 charges, the cubic and quadratic bounds, the three-charge theorem.
3. **The public problem lists**: google-deepmind/formal-conjectures (issue 4682 and the `MaxwellConjecture.lean` file), and the Palomar ledger entry cited in the f0 record.
4. Only then a general web search.

One preprint turned up in a search and was **not read**: hexagonmath.org/pdf/2611.01137v2, titled as an explicit spherical design construction with "a 2,621-fold improvement". Read it before working on section 5 of `README.md` or on the gap n = 11 to 40.

## 2. Formulations that made the searches cheap

### 2.1 Count only index-1 points

For positive charges, degree theory gives m2 − m1 = n − 1 for the numbers of balance points of index 2 and index 1, when all are non-degenerate [P: standard; used in pull request 35]. So

    total = 2·m1 + n − 1.

Maxwell's bound (n−1)² fails exactly when m1 > (n−1)(n−2)/2. For n = 4 that is m1 ≥ 4 (11 points), 13 needs m1 = 5; n = 11 needs m1 ≥ 46; n = 12 needs m1 ≥ 56. Every count in this folder was checked against this identity, and that check is what exposed the duplicate-counting bug in section 3. For mixed signs the corresponding total degree is (n₊ − n₋) − sign(Q) [I].

### 2.2 The inverse map: let the point choose the charges

For positive charges at a_1..a_n and a point x inside their hull with barycentric coordinates λ_j, x is a balance point exactly for the charges q_j ∝ λ_j r_j³, r_j = |x − a_j| [I: both Σ q_j (x−a_j)/r_j³ = 0 and Σ λ_j (x − a_j) = 0 hold, and for four charges in general position the solution ray is unique; `morin2.py`, function `build`].

Use: make the unknowns "shape of the configuration plus a point inside it". The balance equations then hold identically and the charges are positive by construction. For four charges that is 5 shape numbers + 3 softmax coordinates = 8 unknowns, with no constraint left to enforce. The first solver (`extras/morin_solve.py`), which kept free charges and the balance equations as residuals, diverged with charges up to 1e38; this one does not.

### 2.3 Closed forms for flat points of four charges

A flat point at the origin means gradient and Hessian both vanish there. Write w_i = q_i / r_i³ and u_i for the unit vector to charge i, and scale so that Σ w_i = 3. The Hessian condition is Σ w_i u_i u_iᵀ = I. For positive w the 4×3 matrix with rows √w_i u_i then has orthonormal columns, so it extends to an orthogonal 4×4 matrix by one unit column p. Reading off the Gram matrix and then the gradient condition gives [I, checked to 1e-15 by `flat.py`]

    w_i = 1 − p_i²,   u_i · u_j = −p_i p_j / sqrt(w_i w_j),   r_i = p_i / sqrt(w_i),   q_i = w_i r_i³,

with p a unit vector with positive entries. So the whole positive flat family is a three-parameter family with an explicit chart, and a scan over p covers all of it. The same argument with one negative w gives the family in `mixed.py` [I, checked to 1e-14]:

    w_1, w_2, w_3 > 1,  w_4 < 0,  Σ w = 3,   r_i = sqrt(w_i (w_i − 1)) / |w_i|,   u_i · u_j = r_i r_j.

A grid over p² with step 1/120 is 12,300 members and takes about 6 minutes; that is the cheapest complete-looking map in the folder.

### 2.4 Order of a soft point by power series

At a balance point x0 with a one-dimensional kernel v of the Hessian, solve for the curve x(t) = x0 + t·v + w(t), w ⟂ v, on which the gradient is parallel to v, as a truncated power series in t, and expand g(t) = v·∇V(x(t)) = Σ g_m t^m. The point has order k when g_1 = … = g_{k−1} = 0 and g_k ≠ 0, and it then splits into at most k balance points.

`morin.py` does this with plain numpy arrays of series coefficients (`smul` multiplies two truncated series, `spow` raises one to a real power, `grad_series` composes them for the Coulomb gradient). It is exact to rounding, needs no symbolic algebra, and one evaluation to order 10 costs well under a millisecond. Check [F]: against direct evaluation of the gradient on the curve at t = 0.02 the series agrees to about 1e-10 (`morin2.py`, main block).

### 2.5 Normalise by the size of the configuration, never by the distance to the nearest charge

The coefficients g_m have dimensions, so they must be scaled before they are used as residuals or compared across configurations. `scale(a)` is a quarter of the largest distance between charges, and g_m is divided by the largest transverse eigenvalue. The first climb divided by the distance from the point to the nearest charge instead. The solver then "solved" the equations by sliding toward a charge whose strength tends to zero, where every scaled coefficient tends to zero for free. That run is kept as `results/extras/climb0_flawed_scaling.json.gz` and should not be used.

Also filter solutions on the smallest charge ratio (here q_min > 1e-4 of the largest) and on the shape (smallest/largest distance, volume). Each time a search "passed order 5" for positive charges it was one of these degenerate limits.

### 2.6 Harmonic moments at generic directions

The degree-l Taylor term of the potential at the origin vanishes exactly when

    Σ_i q_i r_i^-(l+1) P_l(u_i · x) = 0   for all unit x.

That function of x lies in a space of dimension 2l+1, so it is enough to test it at 2l+3 fixed generic unit vectors (`design.py`, function `tensors`). This replaces explicit derivative tensors, which is where the bug in section 3 was. Each block is divided by Σ |q_i| r_i^-(l+1) so that residuals of different orders are comparable. Two extra residuals fix the overall length and charge scales.

### 2.7 Parameter counting for a point flat to order d

Vanishing of orders 1 to d−1 is d² − 1 equations; n charges give 4n − 5 unknowns after removing rotations and the two scales; the point then counts (d−1)³ times. So d² − 1 ≤ 4n − 5 bounds d, and a single such point can exceed (n−1)² only for n = 11, 12, 14, 15, 17, 18, 19, 22, 23, 26, 27, 32 and 37 [I]. This is a count, not an existence statement: for five positive charges the count allows d = 4 and the search found none.

### 2.8 Local polynomial models for "how many of the (d−1)³ become real"

Near a point flat to order d, after a small perturbation, the balance points near it are the real critical points of a harmonic polynomial: leading part F_d fixed by the configuration, lower harmonic terms free. `realcount.py` (d = 4, 15 free coefficients) and `sextic.py` (d = 6, lower terms restricted to those invariant under a subgroup) fit the polynomial by least squares on monomials, find real critical points by Newton from many random starts, classify them by index, and hill-climb on the count. The free coefficients are a much smaller space than the configurations, and every evaluation is a polynomial, so this is the right place to search. What is wrong in these two scripts is the optimiser, see section 5.

### 2.9 Counting balance points of a given configuration

`count.py`, function `count_nd`: damped Newton from Dirichlet-random points of the hull (positive charges have all balance points inside the hull), step capped at 0.3 of the distance to the nearest charge, then accept a limit only if

- gradient below 1e-11 of the largest single-charge field at that point,
- smallest/largest Hessian eigenvalue above 1e-5,
- barycentric coordinates positive (four charges),
- outside an exclusion ball around a known degenerate point, when one is given,

and merge limits closer than 1e-6 of the configuration size. A missed point lowers a count and cannot raise it. 1,500 to 4,500 starts per configuration were used.

## 3. Bugs and artefacts met, and the check that caught each

| what happened | how it showed | fix |
|---|---|---|
| Newton limits near a degenerate point counted as many separate points (counts up to 243) | totals broke 2·m1 + n − 1 | strict filters and exclusion ball of section 2.9 |
| wrong normalisation let the climb slide into "one charge → 0" | charges of 1e-6 at every "high order" point | section 2.5 |
| order-4 derivative tensor in the first `design.py` was wrong | the icosahedron, whose moments of orders 1 to 5 must vanish, failed at order 4 | section 2.6; icosahedron now gives 2.6e-16 for orders 1 to 5 and 0.33 for order 6 |
| one mixed-sign flat member appeared to have four other balance points | odd one out of 20,000 | re-examined: exactly three; the fourth was a Newton limit beside the flat point |
| `least_squares(method='lm')` refuses fewer residuals than unknowns | exception | pad the residual vector with zeros |
| free-charge solver diverged | charges to 1e38 | inverse map, section 2.2 |
| 737 "order-5 points" reported at first | two code paths shared their first 30 seeds | 707 |

Rule that would have saved the most time: **before trusting any solver, run it on a case with a known answer.** Two such cases are in this folder and cost seconds: the icosahedron for moment routines, and the nine-charge three-triangle design [P: Kintali] for the design solver, which `symdesign.py` finds in 87 of 150 starts.

## 4. Dead ends, with what was spent on each

Do not repeat these as they stand. Each is a negative from random-start numerical search, so each is weak evidence, but a rerun with the same method will give the same answer.

| attempt | cost | outcome |
|---|---|---|
| flat point plus extra balance points, four positive charges, whole family | 14 min | never more than 3 others, never one of index 1 (32,300 members) |
| same with one negative charge | 1 h | 3 others (20,000 members) |
| random small perturbations of flat configurations (`extras/unfold.py`) | 10 min | mostly 3 to 5 balance points, at most 9; the 11 needs a chosen direction [P: pull requests 22, 35] |
| soft points of order ≥ 6, four positive charges | 20 min | order 5 is the ceiling at ordinary charge ratios (707 points, one sign of g_5) |
| soft points with mixed signs, order 9 | 30 min, killed | order 7 exists (mirror-symmetric, signs + + − +); walking toward order 9 sends the point beyond 14 separations with total charge → 0 (`extras/sym_push.py`, `extras/push9.py`, `results/extras/sym_push.json`); order-9 equations not solved (residual 2e-3) |
| five positive charges, point flat to third order | 25 min | none in 120 starts (best residual 0.26) |
| five charges mixed signs, make 25 of 27 real | 15 min | 13 of 27 (`results/extras/realcount_best_0.json`); the leading quartic has an isolated zero, which may cap it [I] |
| seven or eight positive charges in two-ring layouts, flat to fourth order | 10 min | none in 8 layouts × 150 starts |
| icosahedron, make 123 of 125 real | 50 min | 33 with m1 = 11 (`results/extras/sextic_*`) |
| Nelder–Mead cross-check with C5v symmetry | — | crashed (SVD did not converge), abandoned, no result |

## 5. The missing tool

Both local-model searches (section 2.8) hill-climb on an integer, the number of real critical points found by Newton. That objective is flat almost everywhere and noisy, so the climbers stall: 13 of 27 and 33 of 125, where Kintali reports 52 of 64 and 83 of 125 for comparable polynomials.

What is needed instead [I]:

1. compute **all complex** critical points of the polynomial (homotopy continuation, or resultants for the symmetric cases), so the count is exact and nothing is missed;
2. follow them as the coefficients move, and use a smooth objective such as the sum of |Im z|² over the non-real ones, so pairs of complex roots are pushed together onto the real axis;
3. certify the final real, non-degenerate roots with interval Newton (Krawczyk), as the scripts of pull requests 23 and 39 do;
4. keep the index ledger: m1 is what decides the bound.

With that tool the question "what is the largest m1 for a harmonic polynomial of degree d whose leading part comes from a charge design" has an answer for d = 5, 6, 7, and that answer decides n = 11 and 12 for positive charges. Without it, more random restarts of the scripts here are not worth running.

## 6. Timings on 4 cores

| command | time |
|---|---|
| `scan.py grid 120` | 6 min |
| `scan.py rand 7 20000` | 8 min |
| `scan_mixed.py 3 20000` | 1 h |
| `climb.py 0 120 … 2` | 3 min |
| `climb.py 1000 600 … 2` | 15 min |
| `sym_climb.py 0 200` | 2 min |
| `design5.py 5 3 120 k 0`, each k | 25 min |
| `symdesign.py` | 10 min |
| `sextic.py G 1 6 400`, each subgroup G | 12 min |

The scans and the climbs use `multiprocessing` pools of 2 to 4; the design and polynomial searches are single-process, and independent seeds can be run side by side.

The times here and the costs in section 4 are wall-clock figures noted during the runs and rounded; they were not logged by the scripts.

## 7. Files not described in README.md

`extras/` holds scripts that produced numbers quoted in `README.md` or section 4 but were exploratory:

- `unfold.py`: random perturbations of flat configurations.
- `sym_push.py`, `push9.py`: walks along the order-7 family toward order 9. They read `symc0.json` and `sg_31.json` from the working directory; gunzip the files in `results/` first.
- `morin_solve.py`: the first, diverging solver. Kept as a warning only.

`results/extras/`:

- `sym_push.json`: end points of the four walks of `sym_push.py`.
- `realcount_best_0.json`: best lower-order coefficients found for the first + + + − − five-charge solution (13 real of 27).
- `sextic_{C5v,C3v,C2v,D3}_1.json` and `.log`: best coefficients and logs for the icosahedron search.
- `d5_{0,1,2}.log`: logs of the five-charge searches with 0, 1, 2 negative charges.
- `symdesign_C3v_9_control.json.gz`: the 87 nine-charge control solutions. `symdesign9_30.json.gz`: 70 solutions from an earlier control run whose exact command I did not record.
- `climb0_flawed_scaling.json.gz`: the run with the wrong normalisation (section 2.5). Do not use.
- `grid24.json.gz`: a coarse first grid of the positive flat family, superseded by `results/grid120.json.gz`.
- `climb1.log`: log of the first climb.

## 8. The Lean side

The machine-checked proof of "at least 11" is in f0, `org/research/2026-12/maxwell-four-lean/`. Its `README.md` holds the build notes. The reusable parts are three lemmas that do not mention charges: a zero exists in a ball where a Newton-type map contracts (`exists_zero_of_contraction`), an operator-norm bound for 3×3 matrices from entry bounds (`norm_toEuclideanCLM_le`), and their combination into a per-point certificate (`point_certificate`). The same three would certify any finite list of non-degenerate zeros of a smooth map on ℝ³.

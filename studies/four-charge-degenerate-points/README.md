# Degenerate balance points of four and more charges: where can new records come from?

13 December 2026. Written by an AI agent (Claude Code) working for the organisation owner, who signs for it. No person has reviewed this yet. Lane: Record. Status: search evidence, in progress. Nothing here is a proof.

Marks: **[F]** a run in this folder, **[P]** a published source or a pull request of this repository, **[I]** inference.

## Question

Four positive charges can have 11 balance points [P: Kintali, 7 August 2026; this repository, pull requests 22 and 23]. Near the regular tetrahedron 11 is the most possible [P: pull request 35]. Whether 13 is possible anywhere is open. The count is always 3 + 2m, where m is the number of balance points of index 1, so 13 needs five of them.

A large count has to be organised by a degenerate balance point, or it is a global accident. The Hessian of a Coulomb potential has trace zero, so a degenerate balance point is of one of two kinds:

- **flat**: the whole Hessian vanishes;
- **soft in one direction**: one zero eigenvalue, the other two equal and opposite.

This folder maps both kinds over the whole space of configurations, not only near the regular tetrahedron, and counts the balance points that sit elsewhere in the same configuration.

## What was found

### 1. Flat points: never more than three other balance points

Every four-charge configuration with a flat point at the origin and all charges positive is given, up to rotation and scale, by a unit vector p with positive entries [I, checked numerically to 1e-15 by `flat.py`]:

    w_i = 1 - p_i²,   r_i = p_i / sqrt(1 - p_i²),   q_i = w_i r_i³,   u_i · u_j = -p_i p_j / sqrt((1 - p_i²)(1 - p_j²)),

with charge i at distance r_i in direction u_i.

| run | members | most other balance points | any other of index 1 |
|---|---|---|---|
| grid on p², step 1/120 | 12,300 | 3 | no |
| random, including extreme shapes | 20,000 | 3 | no |

[F: `results/SUMMARY.txt`.] In 31,812 of the 32,300 members there are exactly three others, all of index 2. The rest show fewer. Those are members close to a node of the cubic term, where one of the three has merged into the flat point, and extreme shapes where the search may miss points.

A flat point with a smooth cubic term splits into at most 8 balance points [P: pull request 35]. With three others that gives 11 again. So the route "a flat point plus five others" [P: pull request 35 closes it near the regular tetrahedron] finds nothing anywhere in the family.

### 2. Flat points also exist with one negative charge

Three positive charges and one negative charge have a three-parameter family of flat points [F: `mixed.py`, residual 1e-14]:

    w_1, w_2, w_3 > 1,  w_4 < 0,  w_1 + w_2 + w_3 + w_4 = 3,
    r_i = sqrt(w_i (w_i - 1)) / |w_i|,   q_i = w_i r_i³,   u_i · u_j = r_i r_j.

All four charges lie on one side of the flat point. In 20,000 random members the total charge is always negative, and 19,917 have exactly three other balance points, all of index 2 [F]. The one member that showed four was re-examined and has exactly three; the fourth was a Newton limit beside the flat point. Two positive and two negative charges have flat points only when the four charges and the point lie in one plane [I, not scanned].

### 3. Points soft in one direction: order at most 5 unless one charge is tiny

Along the soft direction the potential behaves like t^(k+1); call k the order. Such a point splits into at most k balance points. With eight free parameters, order up to 9 is possible by counting. Order 9 with the right sign would force 13 balance points.

`morin.py` computes the order by power series, and `climb.py` solves for points of rising order. The unknowns are the shape of the tetrahedron and a point inside it; the charges are then fixed and positive.

| run | starts | reached order 5 | reached order 6 or more |
|---|---|---|---|
| seeds 0 to 119 | 120 | 119 | 0 |
| seeds 1000 to 1599 | 600 | 586 | 2 |

[F.] At all 707 order-5 points found the next coefficient has the same sign, and in units of the tetrahedron size it is never above -0.749. The two runs that pass order 5 do so with one charge below 0.0005 of the largest. A second code path (`morin_signed.py 1,1,1,1`) repeats the first 30 starts and agrees. The small-charge regime is the known one of three charges plus one small charge, which gives 9 [P: this repository's README].

At order-5 points the configuration has two other balance points, so 7 in all after splitting [F: 118 of 119 cases; one case shows four others]. Nothing near 13.

### 4. With mixed signs the order goes higher, but only far from the charges

One of 80 starts with signs + + + - reached order 7 at ordinary charge ratios (0.43, 0.26, 0.26, -1) [F: `results/sg_31.json.gz`]. The configuration is mirror-symmetric, which makes every even coefficient vanish. `sym.py` and `sym_climb.py` search that symmetric family directly: 2 of 200 starts reach order 7, none reaches order 9 [F: `results/symc0.json.gz`]. Walking along the order-7 family toward order 9 drives the point away from the charges (to more than 14 times their separation) while the total charge tends to zero; the order-9 equations were not solved (residual 2e-3) [F: `extras/sym_push.py`, `extras/push9.py`, `results/extras/sym_push.json`]. An order-7 point of this kind gives 9 balance points in all, so nothing above 11.

### 5. Five charges: a point flat to third order exists only with mixed signs (in this search)

If the potential is flat to third order at a point, that point counts 27 times, against the five-charge record of 24 [P: Arathoon, Ball, Kvalheim]. `design5.py` solves for such points.

| signs | starts | solutions | best residual when none |
|---|---|---|---|
| + + + + + | 120 | 0 | 0.26 |
| + + + + - | 120 | 4 | |
| + + + - - | 120 | 3 | |

[F: `results/five_charge_order4.txt`; the seven solutions were re-checked to 1e-14 with a second moment routine.] Each of the seven configurations has exactly one other balance point [F]. To beat 24, at least 25 of the 27 would have to become real after a perturbation. A crude search over the 15 lower-order terms (`realcount.py`, 6 restarts of 300 steps on the first + + + - - solution) reached only 13 [F: `results/extras/realcount_best_0.json`]. That search is weak and does not bound the true maximum.

### 6. Seven or eight positive charges: no fifth-order design in the symmetric layouts tried

Kintali's nine-charge record of 68 uses three triangles arranged so that the potential is flat to fourth order at a point. Counting parameters, two rings plus axial charges could do the same with seven or eight charges, which would beat the records of 44 and 51. `symdesign.py` tried eight layouts (two triangles with one or two axial charges, a pentagon with one or two, two squares, a square with two), 150 starts each: no positive solution [F: `results/symdesign.txt`]. The same solver finds the nine-charge three-triangle designs in 87 of 150 starts, so the solver itself works. In that file a best residual of 1e+09 means no start ended at a configuration with distinct, comparable charges at all. An earlier version of the moment routine was wrong at order 4 (it failed on the icosahedron); the results here are from the corrected routine.

### 7. Twelve charges on an icosahedron: far from enough

For positive charges the total is 2·m1 + n - 1, where m1 counts balance points of index 1 [I, from the degree identity used throughout]. So n = 11 needs m1 ≥ 46 and n = 12 needs m1 ≥ 56.

Twelve equal charges at the vertices of an icosahedron make the centre flat to fifth order, so it counts 125 times. `sextic.py` adds lower-order terms invariant under a subgroup and hill-climbs on m1. Best over four subgroups (6 restarts of 400 steps each): 33 real balance points with m1 = 11 [F: `results/icosahedron_sextic.txt`]. Beating the bound of 121 needs 123. The climber is crude (Kintali's ten-charge sextic has 83 real points), so this shows the icosahedron is unpromising, not that it is impossible.

## Where the open ground is now

[P] Kintali's later papers (dated 10 August 2026, shivakintali.github.io) change the picture for large n:

- real charges of both signs: at least (1/48 - o(1)) n³ balance points, and more than (n-1)² **for n = 41 and every n ≥ 43**;
- real charges: at least n²/4 - n + 1 when n is a multiple of 4;
- positive charges: only order n^(3/2), which is below (n-1)² for large n.

Together with the positive examples for n = 4 to 10, Maxwell's bound for real charges is known to fail for n = 4 to 10, 41 and n ≥ 43. **It is not known to fail for n = 11 to 40 or n = 42** (the cubic paper says so for 42). For positive charges nothing is known beyond n = 10. Two web searches on 13 December 2026 found no later work on this gap. Issue 5 of this repository predates all of this.

[I] A single flat point of high order cannot close the whole gap. With n charges the order d is limited by d² - 1 ≤ 4n - 5, and the point then counts (d-1)³ times. That exceeds (n-1)² only for n = 11, 12, 14, 15, 17, 18, 19, 22, 23, 26, 27, 32 and 37, and only if almost all of those become real (Kintali reaches 52 of 64 and 83 of 125). The other values need several scales, as in the cubic paper, or balance points away from the flat point.

## What this does and does not show

- [I] For positive charges, every local mechanism examined tops out at 11. That supports the guess that 11 is the maximum for four positive charges. It does not prove it: 13 could still arise with no degenerate point nearby, and all counts here are numerical.
- The "others" counts use Newton's method from 1,500 to 4,500 random starts per configuration. A missed point lowers a count; it cannot raise one. No interval arithmetic is used in this folder.
- The order-5 sign rule is an observation on 707 points. No proof is offered.
- Sections 5 and 6 are searches from random starts. "No solution found" is weak evidence that none exists.

## Run it

    python3 flat.py                         # checks the positive flat family
    python3 scan.py grid 120 out.json       # 12,300 members, about 6 minutes on 4 cores
    python3 scan.py rand 7 20000 out.json   # 20,000 random members, about 8 minutes
    python3 mixed.py                        # checks the mixed-sign flat family
    python3 scan_mixed.py 3 20000 out.json  # about 1 hour
    python3 climb.py 0 120 out.json 2       # soft points of rising order, about 3 minutes
    python3 morin_signed.py 1,1,1,-1 0 80 out.json
    python3 sym_climb.py 0 200 out.json     # mirror-symmetric family, about 2 minutes
    python3 design5.py 5 3 120 2 0          # five charges, two negative, flat to third order; about 25 minutes
    python3 symdesign.py                    # symmetric positive designs, about 10 minutes
    python3 sextic.py C5v 1 6 400           # icosahedron, about 12 minutes per subgroup
    python3 -I summary.py                   # rebuilds results/SUMMARY.txt from results/*.json.gz

Needs numpy and scipy.

`METHODS.md` records the formulations that made these runs cheap, the bugs met, the dead ends with their cost, and the tool that is missing. Read it before extending anything here.

## Sources

- S. Kintali, "Maxwell conjecture is false for four point charges", 7 August 2026, shivakintali.github.io/papers/Maxwell4.pdf
- S. Kintali, "Lower Bounds for the Maxwell Equilibrium Function for Four, Six, Eight, Nine, and Ten Charges", "A cubic lower bound for electrostatic equilibria" and "A Quadratic Lower Bound for Maxwell's Equilibrium Problem", shivakintali.github.io/papers/
- P. Arathoon, G. Ball, M. Kvalheim, "The Maxwell Conjecture is False", arXiv:2607.27197
- Pull requests 22, 23 and 35 of this repository.

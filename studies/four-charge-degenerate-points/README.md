# Four charges: where can more than 11 balance points come from?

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

All four charges lie on one side of the flat point. In 20,000 random members the total charge is always negative, and 19,917 have exactly three other balance points, all of index 2 [F]. The one member showing four has not been re-examined. Two positive and two negative charges have flat points only when the four charges and the point lie in one plane [I, not scanned].

### 3. Points soft in one direction: order at most 5 unless one charge is tiny

Along the soft direction the potential behaves like t^(k+1); call k the order. Such a point splits into at most k balance points. With eight free parameters, order up to 9 is possible by counting. Order 9 with the right sign would force 13 balance points.

`morin.py` computes the order by power series, and `climb.py` solves for points of rising order. The unknowns are the shape of the tetrahedron and a point inside it; the charges are then fixed and positive.

| run | starts | reached order 5 | reached order 6 or more |
|---|---|---|---|
| seeds 0 to 119 | 120 | 119 | 0 |
| seeds 1000 to 1599 | 600 | 586 | 2 |

[F.] At all 707 order-5 points found the next coefficient has the same sign, and in units of the tetrahedron size it is never above -0.749. The two runs that pass order 5 do so with one charge below 0.0005 of the largest. A second code path (`morin_signed.py 1,1,1,1`) repeats the first 30 starts and agrees. The small-charge regime is the known one of three charges plus one small charge, which gives 9 [P: this repository's README].

At order-5 points the configuration has two other balance points, so 7 in all after splitting [F: 118 of 119 cases; one case shows four others]. Nothing near 13.

### 4. With mixed signs the order goes higher

One of 80 starts with signs + + + - reached order 7 at ordinary charge ratios (0.43, 0.26, 0.26, -1) [F: `results/sg_31.json.gz`]. The configuration is mirror-symmetric, which makes every even coefficient vanish. `sym.py` searches that symmetric family directly. This part is in progress.

## What this does and does not show

- [I] For positive charges, every local mechanism examined tops out at 11. That supports the guess that 11 is the maximum for four positive charges. It does not prove it: 13 could still arise with no degenerate point nearby, and all counts here are numerical.
- The "others" counts use Newton's method from 1,500 to 4,500 random starts per configuration. A missed point lowers a count; it cannot raise one. No interval arithmetic is used in this folder.
- The order-5 sign rule is an observation on 707 points. No proof is offered.

## Run it

    python3 flat.py                         # checks the positive flat family
    python3 scan.py grid 120 out.json       # 12,300 members, about 6 minutes on 4 cores
    python3 scan.py rand 7 20000 out.json   # 20,000 random members, about 8 minutes
    python3 mixed.py                        # checks the mixed-sign flat family
    python3 scan_mixed.py 3 20000 out.json  # about 1 hour
    python3 climb.py 0 120 out.json 2       # soft points of rising order, about 3 minutes
    python3 morin_signed.py 1,1,1,-1 0 80 out.json
    python3 -I summary.py                   # rebuilds results/SUMMARY.txt from results/*.json.gz

Needs numpy and scipy.

## Sources

- S. Kintali, "Maxwell conjecture is false for four point charges", 7 August 2026, shivakintali.github.io/papers/Maxwell4.pdf
- Pull requests 22, 23 and 35 of this repository.

# Why two coordinates suffice for these Coulomb counts

The triangle makes a global check cheap. Every equilibrium for these two charge
configurations has at least two equal coordinates. This reduces the exclusion
problem to a square, while the local existence and Morse index tests still run
in three dimensions.

Both examples put unit charges at the three permutations of $(3,0,0)$.
Writing $P(t)=(t,t,t)$, the other charges are as follows.

| Original data | Extra sites and strengths | Equilibria | Indices 1, 2 | Upper bound on both $\rho$ and $\eta$ | Excluded, covered leaves |
|---|---|---:|---:|---:|---:|
| [Four charges](../../certificates/n4-triangle-plus-centre.json) | $P(1)$ with $2^{-10}$ | 9 | 3, 6 | $2^{-23}$ | 1596, 4 |
| [Six charges](../../certificates/n6-abk-plus-centre.json) | $P(1\pm1/4)$ each with $541/131072$, and $P(1)$ with $2^{-44}$ | 29 | 12, 17 | $2^{-14}$ | 9453, 16 |

Run `python3 -I -B maxwell.py` in this directory. The optional `--fixtures`
compares the sites and strengths with the original rational data, parsing
decimal tokens as strings. All the verifier needs for the proof is in
[maxwell.py](maxwell.py). Each triple $(a,b,m)$ in `SEEDS` proposes every
distinct permutation of $(a,b,b)/2^{64}$ as the centre of a closed cube of
radius $h=2^{-32}$ in the infinity norm, with Morse index $m$. These centres
come from Newton refinement of the original enclosures. Every proposal has
to pass the following tests.

## One equilibrium per cube

For $V(x)=\sum_j q_j/\|x-p_j\|$, write $g=\nabla V$ and $H=Dg$.
A site contributes $-q_j d/r^3$ and $q_j(3dd^T-r^2 I)/r^5$, where
$d=x-p_j$ and $r=\|d\|$. The verifier stores coordinates and charges in
units $1/S$ with $S=2^{64}$. If $Q=S q_j$ and $0<L\le S^2r^2\le U$,
the integer square roots of $Q^2S^{2k}/U^k$ and $Q^2S^{2k}/L^k$,
rounded down and with one added to the latter, bracket $S q_j/r^k$.
Thus the gradient and Hessian intervals use units $1/S^2$ and $1/S^3$.

All cubes are pairwise disjoint within each configuration and avoid the
sites. For each cube $B$ with centre $c$, let $M$ be the rational midpoint
of the interval Hessian $[H](B)$ and check $R M=I$ exactly. The verifier
bounds the contraction and the relative radius about $c$ of the Krawczyk
image by

$$
\rho=\|\,|R|\operatorname{rad}([H](B))\,\|_\infty,
\qquad
\eta=\rho+\|\,|R|\operatorname{mag}([g](c))\,\|_\infty/h,
$$

where magnitude takes the larger absolute endpoint entrywise. Indeed
$I-RH=R(M-H)$. The strict bounds in the table give a contraction
$x\mapsto x-Rg(x)$ mapping the cube into its interior. Its unique fixed
point is a zero of $g$. The same contraction bound keeps the segment
from $M$ to every $H(x)$ in the cube nonsingular, so the determinant sign
is constant. Every actual Hessian is symmetric and traceless. Consequently
$\det M>0$ implies two negative eigenvalues and $\det M<0$ implies one.

## Why this exhausts the equilibria

At a zero of $g$ off the sites, set $w_j=q_j/\|x-p_j\|^3$ and
$W=\sum_j w_j$. The identity $Wx=\sum_j w_j p_j$ places $x$ in
$[0,3]^3$ by positivity. Let $C$ sum $t w_j$ over the axial sites $P(t)$.
Each coordinate $s=x_i$ then solves

$$
3(\|x\|^2+9-6s)^{-3/2}+C-Ws=0.
$$

With $x$ fixed this is a strictly convex function of $s$ on the interval
where the denominator is positive. Three distinct roots are impossible.
The charges are invariant under coordinate permutations, so the square
$(a,b)\in[0,3]^2$ representing $(a,b,b)$ meets every orbit.

The verifier quarters closed squares until every leaf lies inside a
certified cube or excludes zeros. If the enclosing cube contains a site,
exclusion requires the lower bound on that site's field magnitude
$q_j/r_j^2$ to exceed the sum of the other upper bounds. Else write
$F(a,b)=(g_1,g_2)(a,b,b)$. The columns of $DF$ are the first two entries
of $H_{:1}$ and $H_{:2}+H_{:3}$. For a square of centre $z$ and half-width
$w$, any constant row $u$ satisfying

$$
\inf |u[F](z)| > w \sum_{i=1}^2 \sup |(u[DF])_i|
$$

rules out a zero by the mean value theorem. The code tries rows of a scaled
midpoint adjugate and both coordinate projections. Any unresolved leaf at
the precision limit fails the proof.

The counts here recheck the repository's two examples, including $29>25$
for six charges. They give no upper bound for other configurations.
The [statement](https://github.com/google-deepmind/formal-conjectures/blob/fcc65ae968f10a4a6309eeb2197d2f566f4d41c4/FormalConjectures/Arxiv/2607.27197/MaxwellConjecture.lean)
requires non-degeneracy at **all** equilibria. The five-charge disproof
belongs to [Arathoon, Ball and Kvalheim, Theorem 1](https://arxiv.org/abs/2607.27197).
The prior five-charge Lean certification (N0) is Eonwoo Yoo's
[PALOMAR-2026-11-29-000135 v1](https://palomar-registry.org/entry?id=PALOMAR-2026-11-29-000135&version=1).

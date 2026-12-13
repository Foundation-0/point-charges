# Spectral bounds from signed combinations of patch inequalities

A negative patch coefficient can improve a local gap bound. On the
complete four-partite graph with two vertices per part, the catalogue
below gives a raw lower bound of $-2$ with nonnegative coefficients.
Allowing negative coefficients gives $16/7$ with a trace estimate on
the overlap and **4** with its exact spectral radius. The graph itself
has gap 6. The three numbers optimise the respective certificates.

## Transfer identity

Write $b_e=\delta_u-\sigma_e\delta_v$ for an edge $e=uv$ of a simple
graph, with $\sigma_e\in\{1,-1\}$ and $w_e>0$. Set
$L_e=w_e b_e b_e^T$, $L=\sum_e L_e$ and $L_A=\sum_{e\in A} L_e$.
Suppose each positive eigenvalue of $L_A$ lies in $[g_A,M_A]$.
For disconnected or unbalanced patches, use the smallest **positive**
eigenvalue as the lower endpoint. On an unbalanced connected graph the
kernel is trivial, so bounding only the second eigenvalue could miss the
quantity of interest.

A wedge consists of two distinct edges meeting at a vertex. Choose
real $a_A$ so that $\sum_{A\supseteq r}a_A=1$ on every wedge $r$.
Define $t_A=g_A$ if $a_A\ge0$ and $t_A=M_A$ otherwise. Set

$$
s_e=2w_e+\sum_{A\ni e}a_A(t_A-2w_e),\qquad h=\min_e s_e .
$$

Expansion gives an exact sum of positive semidefinite terms

$$
L^2-hL=\sum_A a_A(L_A^2-t_A L_A)+\sum_e(s_e-h)L_e .
$$

Indeed $L_e^2=2w_eL_e$, disjoint products vanish and the wedge
equalities match the remaining ordered products. Each first term has
the required sign by spectral calculus, including the zero eigenspace.
Consequently $\lambda_{\min}^+(L)\ge h$. On a connected graph a null
vector obeys $x_u=\sigma_e x_v$ on every edge. Thus the bound concerns
$\lambda_2$ in the balanced case and $\lambda_{\min}$ in the presence
of a cycle with negative sign product.

This uses the two endpoint quadratics separately. A negative coefficient
on one patch compensates for excess coverage elsewhere. A single
nonnegative linear combination of the two endpoint quadratics on the
same patch gains nothing from simultaneous positive multipliers, since
their sum is $(M_A-g_A)L_A\succeq0$. Local spectra enter alongside
edge weights and the patch incidence pattern. Spectra alone cannot
encode that pattern.

## Joint endpoint version

The support-product construction transfers as well. Let $S$ be the
orthogonal projection onto the range of a patch sum $D=L_A$, and let
$W=\sum_{e\in A}c_e L_e$. The kernel of $D$ is the intersection of
the edge kernels, so $SW=WS=W$. Use $g=g_A>0$, $M=M_A$ and choose
$u\ge0$, $b$ with $r=b^2/g-uM\ge0$. Then

$$
\begin{aligned}
0&\preceq (W-bS)^2+u(D-gS)(MS-D)+r(D-gS)\\
 &=W^2-uD^2-2bW+(b^2/g+ug)D.
\end{aligned}
$$

The product is positive because its factors are commuting positive
operators. Thus an alternative cover can match each wedge $\{e,f\}$
by requiring the sum of $c_e c_f-u$ over the patches containing it
to be one. In that case the gap bound is

$$
\min_e\left(2w_e-
\sum_{A\ni e}\left[2w_e(c_e^2-u)-2bc_e+b^2/g+ug\right]\right),
$$

where $c_e,u,b,g$ are local to each summand. With $u=0$, constant
$c_e=1$ and $b=g$, the local term is $D^2-gD$. With $W=0$ and
$b^2=uMg$ it is $u(MD-D^2)$. The latter identity uses only $b^2$.
The verifier checks the joint identity on every template with a
nonconstant profile. The numerical optimisations below use the
separate endpoint quadratics, so their duals apply to that subclass.

## Two overlap experiments and matching duals

Adjoin two nonadjacent tips to a core, joining each tip to every core
vertex. Use exactly the two branches (core plus one tip), the core
itself, and **all** two-edge wedges. All edges have unit weight. Assign
$x$ to each branch and $z$ to the core. The remaining wedge coefficients
are uniquely fixed by coverage. The trace column relaxes only the
core radius to $2|E_{\rm core}|$. The lower-only column is the
nonnegative Knabe-style patch-square comparison. Each entry gives
$h$ followed by $(x,z)$.

| Core | Graph | Lower only | Trace | Exact endpoints | True gap |
|---|---|---|---|---|---|
| $K_3$ | $K_5$ minus an edge | $0$ at $(1/2,0)$ | $3$ at $(1,0)$ | $3$ at $(1,-1)$ | 3 |
| $K_{2,2,2}$ | $K_{2,2,2,2}$ | $-2$ at $(1/2,0)$ | $16/7$ at $(6/7,0)$ | $4$ at $(1,-1)$ | 6 |

The core has positive spectrum $\{3\}$ or $\{4,6\}$ respectively.
The branches have $\{4\}$ or $\{5,7\}$. Wedges have $\{1,3\}$.
For the second graph and $x=1,z=-1$ only the six wedges joining tips
via a core vertex remain. The edge scores are $2+3-1=4$ at each tip
and $2+2\cdot3-4=4$ on the core. The exact global gaps follow by
subtracting the Laplacian of a nonempty matching from that of the
complete graph. The matching has norm 2, attained on a tip difference.

**Why the disjoint rule matters.** For commuting positive blocks one
often also imposes $\sum_{A\supseteq r}a_A\le1$ for disjoint edge
pairs $r$, leaving positive products as slack. In the second trace
experiment this would force $2x+z\le1$ because the core contains
disjoint edges. With this extra rule the optimum drops to $-16/23$ at
$(14/23,-5/23)$. For incidence blocks those products are zero, so
the unrestricted optimum $16/7$ applies. The comparison changes only
the pair constraints and keeps the local inputs fixed.

**Dual proof.** Put nonnegative masses $p_e$ of total one on edges and
real prices $q_r$ on wedges. In the capped experiment also allow
nonnegative prices on disjoint pairs. Require on each patch

$$
(g_A-2)\sum_{e\in A}p_e \le \sum_{r\subseteq A}q_r
\le (M_A-2)\sum_{e\in A}p_e .
$$

Drop the right inequality in the lower-only class. Multiplying by each
coefficient with its correct sign, then using coverage, gives
$h\le\sum_e p_e s_e\le 2+\sum_r q_r$. The verifier constructs
these duals directly and checks **every** patch inequality and equality
of objectives. No symmetry restriction on competing coefficients is
needed. On $K_{2,2,2,2}$ the total tip-edge masses for lower, trace,
exact and capped are $1,1/7,1,17/23$, spread uniformly on each edge
orbit. These optima concern the displayed catalogue. Other information
can do better.

For example the pure triangle complex of $K_{2,2,2,2}$ has four
triangles per edge. Each vertex link is $K_{2,2,2}$ with normalised
gap $4/4=1$ and normalised radius $6/4=3/2<2$. [Oppenheim's descent theorem, Theorem 1.4](https://arxiv.org/pdf/1709.04431#page=3)
gives a normalised lower bound $2-1/1=1$, hence combinatorial gap at
least 6. The verifier checks the links and multiplicities. On
the Hamming graph, vertices have disconnected triangle links and the bipartite
examples have no triangles, so this comparison has no such input there.

## Benchmarks

All gaps use the combinatorial Laplacian. The additive path comparison
is the [McKay bound in Mohar, Theorem 4.1](https://www.math.ucdavis.edu/~saito/data/LapEig/mohar-diameter.pdf#page=10)
$4/(ND)$ for a connected unweighted graph of diameter $D$. Indeed the
squared range of a mean-zero vector is at least four times its mean
square, and Cauchy–Schwarz along a shortest path bounds that range
squared by $D$ times the energy. Diameter is checked by breadth-first
search, using vertex transitivity for the large examples.

| Graph | $N$ | Patches | Raw $h$ | $4/(ND)$ | Additional comparison |
|---|---|---|---|---|---|
| Cycle | 1000 | wedges | 0 | 1/125000 | |
| Square torus | 900 | squares and straight wedges | 0 | 1/6750 | |
| Square torus | 900 | squares and winding rows and columns | 1/24 | 1/6750 | |
| Honeycomb torus | 968 | hexagons | 0 | 1/7018 | |
| All transpositions of $S_6$ | 720 | $K_{3,3}$ and squares | 6 | 1/900 | exact |
| Hamming graph $K_{10}^{\square 3}$ | 1000 | lines and squares | 10 | 1/750 | exact |
| Cubic $\mathrm{PSL}_2(5)$ | 60 | triangles and wedges | $-2$ | 1/150 | $\ge31/250$ |
| Cubic $\mathrm{PSL}_2(7)$ | 168 | triangles and wedges | $-2$ | 1/504 | $\ge43/500$ |
| Cubic $\mathrm{PSL}_2(11)$ | 660 | triangles and wedges | $-2$ | 1/2805 | $\ge31/1000$ |

All these covers use coefficient one, so the two endpoint classes
tie on the specified patches. Each wedge occurs exactly once, which
forces each coefficient. Nonpositive entries are vacuous. The cycle
and two lattice covers with contractible patches repeat on arbitrarily
large tori. A positive size-independent claim from those identical
counts would contradict slowly varying test vectors. For instance a
coordinate cosine of period $m$ has squared norm proportional to the
volume and each squared edge difference is $O(m^{-2})$. In the
honeycomb convention both sites of a cell take the same value, and
a translation followed by cell inversion and sublattice exchange
gives transitivity. On the $30$ by $30$ torus a winding cycle changes
the input. Its lower bound $1/24$ is certified by rational factors.

* On the transposition graph, disjoint moves generate squares and
  overlapping moves lie in a unique three-letter subgroup. Its cosets
  give the $K_{3,3}$ patches. Each edge lies in four such cosets.
  The score is $2+4(3-2)=6$, attained by a centred coordinate of a
  permutation. This recovers a special case of the
  [interchange process theorem](https://arxiv.org/abs/0906.1238).
* On the Cayley graph of $(\mathbb Z/10)^3$ with all nonzero single
  coordinate shifts, lines have gap 10 and every mixed wedge lies
  in a coordinate square with gap 2. The score is 10, attained by a
  centred function of one coordinate.
* For cubic Cayley graphs use right multiplication modulo signs by
  $S=\left(\begin{smallmatrix}0&-1\\1&0\end{smallmatrix}\right)$,
  $T=\left(\begin{smallmatrix}0&-1\\1&1\end{smallmatrix}\right)$
  and $T^{-1}$. See [Karlsson and Kashaeva](https://arxiv.org/abs/2506.02340)
  for the modular presentation. Here all edges have unit weight.
  Each involution edge is in four uncovered wedges after the triangles,
  giving $2-4=-2$. The last column uses a separate walk comparison.
  Let $P=I-L/4$ and let $c$ be the smallest entry of $(4P)^{128}$
  in the identity row. Left translations give the same minimum in
  every row. Thus $I-P^{128}$ dominates the complete graph Laplacian
  with edge weight $c/4^{128}$. Equivalently, triangle patches of this
  complete subgraph give $2w+(N-2)w=Nw$. A proposed lower bound $b<4$
  follows from $(4-b)^{128}\ge 4^{128}-Nc$. The verifier counts
  walks and tests this inequality in integers. These are finite graph
  checks, with no assertion about a uniform gap as the prime grows.

**Nonuniform weights and signs.** Join two triangles of edge weight
$3/2$ by a matching of weight 2. Use the two triangles and three
rectangular faces. With all signs positive the certificate gives 2,
while the true gap is 4. With negative triangle edges and positive
matching it gives the exact smallest eigenvalue $3/2$. Each rectangle
is balanced with positive spectrum $3,4,7$. The triangle spectra are
$0,9/2,9/2$ or $3/2,3/2,6$ respectively. The two layers have identical
triangle operators, so their symmetric and antisymmetric subspaces
give those eigenvalues and the same values shifted by 4. The checker
also tests explicit eigenvectors. This example shows that a wedge
cover can lose information even when every local endpoint is exact.

## Reproduction

Run in this directory with standard Python.

```sh
python3 -I -B search.py | diff -u factors.json -
python3 -I -B verify.py
```

The generator interpolates the two edge scores on affine pieces of the
symmetric cover problem and computes sparse rational LDL factors by
elimination. The independent verifier reconstructs both Grams from
their columns, embeds the patches into the graphs, checks every wedge,
tests dual feasibility and runs negative controls. The JSON records
each local lower and upper bound followed by the two factor lists.
A column entry consists of its positive pivot and index-value pairs.
Zero pivots contribute nothing. The signed prism stores the sign in
the edge weight in code, with its absolute value used for the diagonal.

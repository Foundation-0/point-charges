# Patch squares on three periodic lattices

With $n$ even, the square patch of Gosset and Mozgunov has $m=2n^2$
bonds. In the class of concentric shell weights, the sharp sufficient
local gap changes from $8/(n+2)^2$ to

$$
\frac{m^2-2n}{m\left(n^2(n+2)^2/4-1\right)} .
$$

This is strictly smaller for every even $n>2$. On the honeycomb lattice
one can allow an independent coefficient on every bond of each cluster.
For two fused hexagons the threshold changes from $44/137$ to $468/1463$.
The single hexagon gives no change. On the triangular lattice, even
counting all adjacent edges of a wheel as equivalent would give an
incorrect test. The tables separate the information needed in each case.

## Inputs and results

On a sufficiently large periodic quotient let $H=\sum_e P_e$ with
orthogonal projectors, commuting on disjoint edges, with a common
zero vector. For a patch let $h$ denote the sum over its $m$ edges.
Assume $\operatorname{spec}(h)\subseteq\{0\}\cup[g,M]$ for **every**
translated, reflected and rotated copy. The operators may vary. Use all
plane placements modulo the period lattice. Take the shortest nonzero
period longer than twice the largest patch diameter plus four, in units
of the bond length. This suffices to lift every relevant pair uniquely
relative to its first edge. The bounds are uniform along growing tori
when the local hypotheses hold uniformly. No assertion about a choice of
infinite-volume ground-state representation is needed.

The columns give strict thresholds $g>t$ for three nested certificate
classes. K uses a uniform Knabe square, W allows spatial weights and C
retains both spectral endpoints with $M=m$. Each row uses its own
geometry. Improvements over W are in the last column. All entries are
exact, including the ties. Values above one can be uninformative, for
instance if a single violated bond is possible.

| Patch | $m$ | K | W | C | W minus C |
|---|---:|---:|---:|---:|---:|
| Square cross, honeycomb Y or triangular star | 4, 3, 6 | 1/2 | 1/2 | 1/2 | 0 |
| Square $P_2$ | 8 | 1/2 | 1/2 | 1/2 | 0 |
| Square $P_4$ | 32 | 1/4 | 2/9 | 127/572 | 1/5148 |
| Square $P_6$ | 72 | 1/6 | 1/8 | 431/3450 | 1/13800 |
| Square $P_8$ | 128 | 1/8 | 2/25 | 341/4264 | 3/106600 |
| Honeycomb hexagon | 6 | 1/2 | 1/2 | 1/2 | 0 |
| Two fused hexagons | 11 | 4/11 | 44/137 | 468/1463 | 256/200431 |
| Three hexagons meeting at a vertex | 15 | 3/10 | 25/104 | 147/614 | 31/31928 |
| Hexagon with all six outgoing bonds | 12 | 1/4 | 1/5 | 47/236 | 1/1180 |

For a full rectangle or a triangular cluster we first use **only its
own spectrum**. The weighted square can distinguish one boundary bond
at a time, with arbitrary mixtures of such squares. We also use general
squares at each vertex. Rectangles count sites, and the wheel consists
of the six triangles incident on one vertex.

| Patch | $m$ | K | W | C | W minus C |
|---|---:|---:|---:|---:|---:|
| $2\times2$ | 4 | 3/2 | 3/2 | 3/2 | 0 |
| $2\times3$ | 7 | 1 | 19/20 | 114/121 | 19/2420 |
| $3\times3$ | 12 | 2/3 | 21/32 | 238/363 | 7/11616 |
| $4\times4$ | 24 | 5/12 | 117/305 | 3679/9604 | 1573/2929220 |
| Triangle | 3 | 25/12 | 25/12 | 25/12 | 0 |
| Diamond | 5 | 2 | 111/56 | 333/169 | 111/9464 |
| Wheel | 12 | 3/2 | 3/2 | 3/2 | 0 |

A distinct cover adds two-edge patches. **Require gap at least $5/6$
on straight pairs on the square lattice, or at least $9/10$ on both
$120^\circ$ and straight pairs on the triangular lattice.** No extra
gap is required on the smallest angle. W and C now allow arbitrary edge
weights on the main patch. These are conditional results.

| Main patch | K | W | C | W minus C |
|---|---:|---:|---:|---:|
| $2\times2$ | 2/3 | 2/3 | 2/3 | 0 |
| $2\times3$ | 11/21 | 21/41 | 68/133 | 5/5453 |
| $3\times3$ | 7/18 | 5/14 | 1045/2934 | 10/10269 |
| $4\times4$ | 5/18 | 2/9 | 427/1926 | 1/1926 |
| Triangle | 4/5 | 4/5 | 4/5 | 0 |
| Diamond | 17/25 | 19/28 | 2052/3025 | 19/84700 |
| Wheel | 9/20 | 36/85 | 693/1640 | 27/27880 |

**Upper bounds are model inputs.** Even on a bipartite graph, a common
unit eigenvector of all projectors forces $M=m$. This happens for the
fully polarised vector of the spin-$3/2$ maximal-spin honeycomb AKLT
projectors. These calculations give gap tests on its interaction geometry.
They do not verify the AKLT local gaps.

For a concrete different model give each site orthogonal labels for idle
and for each neighbour. Project onto mutual selection along a bond. The
violated bonds in every basis state form a matching and every matching
occurs. The all-idle vector gives frustration freeness and single bonds
give gap one. The verifier finds matchings reaching $\lfloor |V|/2\rfloor$
on the following patches. The resulting exact radii apply more generally
whenever that upper bound is independently known. We use no matching
relations in the certificate class itself.

| Cover | $M$ in order | C at that radius |
|---|---|---|
| $P_4,P_6,P_8$ | 12, 24, 40 | 47/212, 143/1146, 319/3992 |
| Two, three, outgoing hexagons | 5, 6, 6 | 204/641, 285/1198, 23/116 |
| $2\times3,3\times3,4\times4$ with pairs | 3, 4, 8 | 26/51, 325/918, 139/630 |
| Diamond, wheel with pairs | 2, 3 | 627/925, 153/365 |

## Certificate classes and the spectral term

Let $G$ project onto the support of $h$. Since $\ker h$ is the common
kernel, $P_eG=GP_e=P_e$ for each patch edge. Use only these reductions,
idempotence and disjoint commutation for coefficient comparison. All
classes allow nonnegative sums of disjoint products and squares of real
linear combinations of bonds incident at a single vertex. The first and
third tables also allow squares of arbitrary real global bond sums. In
the third table include $h_2^2-(1-1/q)h_2$ for the stated pairs,
where $h_2$ is their sum and $q=2(z-1)$ at lattice degree $z$.

* K adds squares $(W-bG)^2$ with $W$ proportional to $h$, and
  nonnegative multiples of $h-gG$.
* W extends the allowed profiles $W=\sum_e w_eP_e$. Use independent
  weights except on $P_n$ (constant on each shell) and in the second
  table. In that table take $W=xh+yP_j$ for any one edge touching a
  vertex of less than maximum patch degree. On regular patches allow
  every edge. Different squares may mark different edges.
* C adds $uG+vh+ph^2$ whenever $u+vt+pt^2\ge0$ on $[g,M]$.

There is no symmetry or sign requirement on competing profiles within
these spaces. In particular, sharpness in the second table does not
extend by this proof to arbitrary global linear squares.

The separate inequality $h(mI-h)\succeq0$ already equals
$\sum_{e<f}(P_e-P_f)^2$. To exploit the endpoints jointly put
$a=1/(Mg)$ and form

$$
(W-G)^2+a(h-gG)(MG-h)
=W^2-ah^2-2W+(1/g+1/M)h .
$$

The last product on the left is positive by functional calculus. With
$X=h-gG$ and $Y=MG-h$ it equals $(XYX+YXY)/(M-g)$ for $g<M$ and
vanishes at equality. K and W instead add $h/g-G$ to the same square,
which sets $a=0$ and removes $1/M$ in the linear coefficient. Thus the
actual SOS vectors, including the support coefficient, are $(w,-1)$.

## Deriving the thresholds

Write a formal symmetric second-moment matrix $D$ indexed by lattice
bonds, with diagonal one. Its off-diagonal entries are specified below.
For a patch partition into $r$ groups let $B$ be the compression by the
group indicators (sum the entries over each pair of groups) and $u$ the
vector of group sizes. Set

$$
T=\mathbf1^TB\mathbf1,\quad x=B^{-1}u,\quad S=u^Tx .
$$

For the marked-edge class maximise $S$ over eligible marks, using the
two groups consisting of the other bonds and the marked bond. All
winning $B$ are positive definite. The choice $x$ maximises
$2u^Tx-x^TBx$ by completing the square. Lift $x$ to the individual
weights $w$. In K the one-group solution is $m/T$ on each edge with
$S_K=m^2/T$. The sharp thresholds and improvement are

$$
t_K=T/m,\qquad t_W=m/S,\qquad t_C=\frac{mM-T}{MS-m},\qquad
t_W-t_C=\frac{ST-m^2}{S(MS-m)} .
$$

Here $ST\ge m^2$ by Cauchy–Schwarz. For example the outgoing hexagon
has weights 6 on the ring and 4 on the spokes. Its $S=60,T=3$ give
$t_C=141/708=47/236$. The optimisation alone only gives candidate
values. To show sufficiency we must balance every overlapping pair.

## Completing the global identity

For a chosen threshold $t$ and $g\in[t,M]$, set
$F=d(1/t-1/g)$ with $d=m$ in K and W and $d=m-T/M$ in C.
We give a certificate for

$$
\beta H^2-FH\succeq0,\qquad \operatorname{gap}(H)\ge F/\beta .
$$

Sum over all plane placements with factor $1/4$. There are four
isometries taking a fixed bond to a specified bond, counting both
endpoint orders and both reflections. This holds also for honeycomb
edges, whose three outward directions alternate by sublattice. Count
placements with multiplicity even for symmetric patches. At a fixed
bond the resulting diagonal coefficient is

$$
D_0=\sum_i(w_i^2-a-2w_i+1/g+\eta),\qquad
\eta=\begin{cases}1/M&\text{in C},\\0&\text{otherwise}.\end{cases}
$$

For each other bond $f$, let $c_f$ be the sum of $(w_iw_j-a)/4$
over placements sending ordered patch bonds $(i,j)$ to this ordered
pair. Absent pairs have coefficient zero.

* In tables one and three let $\beta$ be the coefficient at the
  smallest incident angle. In table one all adjacent coefficients
  equal it. In table three fill each shortfall $\delta=\beta-c_f$
  with $\delta[h_2^2-(1-1/q)h_2]$ once per unordered pair. This adds
  $\delta/q$ to each endpoint diagonal. The final diagonal is
  $\beta-F$.
* For table two take $\beta$ at the opposite side of an elementary
  square or rhombus, except for the triangle where it is one sixth of
  the $60^\circ$ coefficient. At each vertex add a circulant Gram on
  its incident edges in cyclic order. Give it diagonal
  $(\beta-F-D_0)/2$ and off-diagonals $\beta-c_f$ at their respective
  angles. Each edge has two ends. Each adjacent pair occurs once.
  This fixes the diagonal and all adjacent products.
* For every disjoint unordered pair add
  $2(\beta-c_f)(P_eP_f)^*(P_eP_f)$. This supplies the remaining
  ordered coefficients.

[The verifier](verify.py) checks $\beta>0$, the full list of
shortfalls, diagonal identities and positive semidefiniteness by
rational LDL at $g=t,M$. Every coefficient is affine in $1/g$, so
these two checks prove the entire interval by convexity. Squares at
intermediate gaps may also use the interpolated Gram factors.
For instance the outgoing hexagon gives
$\beta=252-9/(12g)$ in C, hence a positive bound already at $g=1/5$.

## Sharpness and minimal support moments

Define a real functional $\ell$ on the reduced words by $\ell(P_i)=1$,
$\ell(P_iP_j)=D_{ij}$. Fix a bond as origin. Specify every incident
moment by the angle between the two outward rays at the common vertex.

* In tables one and three use $-1/q$ on incident pairs and zero on
  disjoint pairs. Then $D$ is the line graph Laplacian divided by $q$,
  positive semidefinite of rank $|E|-1$. Each extra pair inequality
  evaluates to zero.
* In table two use $\cos\theta$ on incident pairs. Give the bonds
  opposite the origin in an elementary square or rhombus mass
  $1/(z-2)$ each, with other disjoint moments zero. The triangle row
  is exceptional. There use $(1+11\cos\theta)/12$ and no disjoint
  mass. Star restrictions are Gram matrices of unit directions, or
  their convex combination with the all-ones matrix. These formulas
  use only rational cosines. This $D$ need only test the stated squares.
  For example three successive collinear bonds in the square case
  give an indefinite block.

Each row sums to zero, including the diagonal. For the cosine case the
two stars each contribute $-1$ off the diagonal and the opposite bonds
contribute one in total. All disjoint moments are nonnegative.

For any allowed partition the local moment block, with support last, is

$$
\begin{pmatrix} B&u\\u^T&S\end{pmatrix}.
$$

Positivity imposes $S\ge u^TB^{-1}u$ for positive definite $B$.
For the winning partition equality holds. This gives the **least
possible support entry and rank for these bond moments**. The augmented
block has rank $r$, and $B-uu^T/S$ has rank $r-1$ with null vector
$x$. For K take $S_K$ instead, giving rank one. In table two the
verifier checks every eligible mark at the same $S$. Thus a mixture
of different marks cannot evade this test. We do not infer a minimum
rank over different assignments of the pair moments.

In K and W the lower spectral term has value zero at its own threshold.
In C the moments $(S,m,T)$ of $(G,h,h^2)$ have a positive measure
representation with mass $(m-St_C)/(M-t_C)$ at $M$ and the rest at
$t_C$. Both masses are nonnegative by the threshold formulas and
$ST\ge m^2$. If strict, the two atoms are necessary by the positive
variance. At equality a single atom suffices. This tests **every**
allowed nonnegative quadratic even if the postulated gap is smaller.
Consequently $\ell(H^2-\alpha H)=-\alpha |E|$ rules out every
$\alpha>0$ at or below each stated threshold in its class. These
formal obstructions need no physical representation as states.

## All even square patches with two rough sides

Take $P_n$ with $n$ rows and $n+2$ columns of sites, removing the two
outer columns of vertical bonds. Include its quarter turn. Write
$R=n/2$ and use the nested patches $P_{2j}$ with the same centre.
Shell $j$ is the increment at step $j$. Here we prove the formulas
for all $R\ge1$ with $M=m$, independently of the finite enumeration.

For $l=2j$, the horizontal bond midpoints in the two orientations
form centred rectangles of sizes $(l+1)\times l$ and $(l-1)\times l$.
Vertical midpoints have sizes $l\times(l-1)$ and $l\times(l+1)$
respectively. Their combined diagonal count for a fixed horizontal
bond is $2l^2$. At a horizontal unit shift the combined count is
$l^2+l(l-2)=2l(l-1)$, and at a vertical unit shift it is
$(l+1)(l-1)+(l-1)^2=2l(l-1)$. At a perpendicular pair the minimal
absolute offsets are $(1/2,1/2)$, giving $l(l-1)$ in each orientation.
Larger offsets cannot increase any interval intersection. Thus every
adjacent coefficient is the same and dominates all disjoint ones.
For two distinct nested sizes even the smaller rectangle shifted
by an incident displacement fits inside the corresponding larger one,
since the side parameter increases by at least two. Hence all such
mixed counts at incidence reach the full diagonal count of the
smaller size, also an upper bound for any displacement.

Expand a shell profile $x$ in these indicators with coefficients
$y_j=x_j-x_{j+1}$ and $x_{R+1}=0$. The diagonal minus adjacent
coefficient, which equals the dual quadratic form, is therefore

$$
x^TBx=\sum_{j=1}^R 4j y_j^2,\qquad u^Tx=\sum_{j=1}^R 8j^2 y_j.
$$

It follows that $T=4R$, $y_j=2j$ at the optimum, and
$x_j=R(R+1)-j(j-1)$, $S=4R^2(R+1)^2$. This diagonalisation also gives
an explicit rational factorisation of $B$. All mixed indicator
coefficients in the autocorrelation are nonnegative. In C only the
outer coefficient $y_R^2$ decreases, by
$a\le(S-1)/(m^2-T)<1$. Hence all disjoint remainders remain nonnegative
and the common adjacent coefficient is positive. Since the local
square evaluates to zero under the dual at the threshold, or directly
by expanding $D_0-\beta$, the gain is exactly $F$ above. The K
profile is constant and uses the outer indicator alone. This proves
the three claims including sufficiency at all sizes with strict input
gap. For $R>1$ the maximising profile is nonconstant so $ST>m^2$.

## Comparison with published criteria

The shape, shell profile and overlap method are those of
[Gosset–Mozgunov, Theorem 5 and equations (51)–(62)](https://arxiv.org/pdf/1512.00088#page=12).
Their equation (62) gives the sharper threshold
$8(n-1)/[(n+2)(n^2+2n/3-4/3)]$ within the theorem's $8/n^2$.
At $n=4,6,8$ it gives $3/13,15/116,7/85$. On the same patch
our support square uses the total profile sum in place of the
minimum directional mean in their estimate. It gives $8/(n+2)^2$
even before the endpoint correction. Cross multiplication reduces
the strict comparison to $n>2$. The leading asymptotic constant
remains eight.

K implements the uniform counting method of
[Knabe](https://doi.org/10.1007/BF01019721) on the actual covers here.
The marked-edge rows include the vertex correction and the conditional
rows include the listed pair inputs. The table values are derived
here. Published tests for other shapes cannot be compared by
substituting a face count for a side length.

* [Lemm–Mozgunov, Theorem 3.10](https://arxiv.org/pdf/1801.08915#page=18)
  uses open rhomboids and a minimum over subregions with a
  model-dependent $C_2 n^{-3/2}$. The [open-chain comparison](../open/)
  uses their explicit one-dimensional expression.
* [Anshu](https://arxiv.org/abs/1909.01516) obtains inverse-square
  scaling via coarse graining on finite-dimensional lattices.
  [Lemm–Xiang, Sections 2.1–2.4](https://arxiv.org/pdf/2112.07756#page=3)
  give the comparison for Euclidean boxes and separate slanted
  honeycomb and triangular grids. Their latter thresholds at side
  length $l\ge10$ are $228/(55l^2)+108/l^3$ and
  $144/(5l^2)+432/l^3$. Even their smallest tabulated grids have
  $l=3$. None of these formulas supplies a threshold for a single
  hexagon, a dimer or a six-triangle wheel.
* [Lemm–Sandvik–Wang](https://arxiv.org/pdf/1910.11810#page=2)
  use a different 36-site weighted AKLT subsystem. The
  [exact model here](../engine/) allows direct spectral checks on
  honeycomb stars and a torus.

## Files

[profiles.json](profiles.json) gives two integer endpoint coordinates,
a group index and a weight per bond. The triangular and honeycomb bases
meet at $60^\circ$. [summary.txt](summary.txt) has columns
$name,m,M,T,S,t_K,t_W,t_C$. The suffixes `-pairs` and `-tight` denote
the extra pair hypotheses and the matching radius respectively.
[factors.txt](factors.txt) gives the name and rank, followed by one
positive pivot and its full unit lower column per line, for the
augmented winning block in group order with support last.

[search.py](search.py) solves the compressed systems by row reduction.
[verify.py](verify.py) independently reconstructs the geometry and
moments by rooting ordered pairs, verifies stationarity, factors the
Gram matrices and multiplies the columns back. It accepts `--factors`
to print the ledger. The [suite](../check.sh) compares the generated
data and rejects altered geometry, coefficients, groups, thresholds,
rank and null pivots.

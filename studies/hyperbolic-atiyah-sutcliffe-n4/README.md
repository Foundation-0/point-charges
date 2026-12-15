# Hyperbolic Atiyah–Sutcliffe determinants at four coplanar points

The planar hyperbolic four-point problem separates cleanly once the geodesics, not merely their endpoints, are constrained. Convex configurations become a finite positive-coefficient boundary calculation; the strictly interior configuration needs the incidence relations between the three geodesics. Without those relations the corresponding polynomial really does have negative coefficients, down to `-1662`, so the large positive certificate is not a cosmetic rearrangement.

**Theorem, exact computer-assisted.** For four pairwise distinct finite points in a totally geodesic $\mathbb H^2\subset\mathbb H^3$, including every convex, strictly interior and collinear case, the normalized determinant is real and

$$
 D_4^2\ \ge\ \prod_{i=1}^4D_3(q_{\widehat i})\ \ge\ 1,
 \qquad D_4\ge1.
$$

Both displayed inequalities are strict unless all four points lie on one geodesic, when $D_4=1$. Consequently C3, C2 and C1 hold on this whole planar domain. Every triple in $\mathbb H^3$ is planar and satisfies $D_3\ge1$, with equality precisely on one geodesic. The argument gives **no general C3 or C2 result for noncoplanar quadruples**. Its polynomial computations are finite exact identities and sign checks over real coordinates; their verification is external to Lean.

## Definitions and normalization

Use the Klein-ball endpoint and determinant definitions in Tarłowski's [pinned challenge file](https://github.com/tomasztarlowski/atiyah-sutcliffe-counterexamples/blob/6240556d8c00507a36dcc2083ce8a2d22ca21701/Challenge.lean). For $a,b$ in the open unit ball, let $v=b-a$, $t=v\cdot v$ and $h=a\cdot v$. The oriented endpoints are

$$
 a-\frac ht v\ \pm\ \frac{\sqrt{h^2+t(1-a\cdot a)}}{t}v,
$$

with plus toward $b$. At $(x,y,z)$ use the lift $(1+z,x+iy)$, or $(x-iy,1-z)$ in the opposite nonsingular chart. Write $\psi_{ij}=(a_{ij},b_{ij})$ for the lift at the endpoint toward $j$ from $i$. On an ordered subset $S$ define

$$
 N_S=\det\left([T^k]\prod_{j\in S\setminus\{i\}}(a_{ij}+b_{ij}T)\right)_{i\in S,\ 0\le k<|S|},
$$

$$
 E_S=\prod_{i<j\in S}\det(\psi_{ij},\psi_{ji}),
 \qquad D_S=N_S/E_S.
$$

Opposite endpoints are distinct, so the denominator does not vanish. Rescaling one lift cancels. A common $g\in\mathrm{GL}_2$ multiplies both determinants by $(\det g)^{\binom{|S|}{2}}$, and reordering points changes both signs together. One may therefore straighten the ideal circle of any plane by a Möbius transformation and use real lifts $(1,u)$ or $(0,1)$ at infinity. Reflection conjugates the determinant, which is harmless for the inequalities here.

In upper half-plane coordinates $(x,h_0)$ write $t=x^2+h_0^2$. The Klein chart

$$
(2x/(t+1),0,(t-1)/(t+1))
$$

gives the reciprocal boundary slope, equivalently the two lift coordinates are swapped. A geodesic with endpoints $u,v$ has equation $t=(u+v)x-uv$.

C1 means nonzero determinant, C2 means $|D_n|\ge1$, and C3 means

$$
|D_n|^{n-2}\ge\prod_i|D_{n-1}(q_{\widehat i})|.
$$

Here $D_2=1$. Each edge occurs in two of the four triples and the same lifts are used throughout. Once $D_3\ge1$ is established, C3 for a planar quadruple is exactly

$$
F=N_{1234}^2-N_{123}N_{124}N_{134}N_{234}\ge0,
\qquad
D_4^2-\prod_iD_{\widehat i}=F/E_{1234}^2.
$$

The numerical verifier instead encloses $|D_n|^{2(n-2)}-\prod_i|D_{\widehat i}|^2$, which has the same sign. Nonvanishing and continuity on the connected space of distinct ordered planar points fix the sign of $D_4$ by a collinear example.

## Axis reduction and equality

For $k$ points on the vertical axis ordered by increasing height, plus one point on the right, let $u_i,-v_i$ be the ideal endpoints toward and away from the last point. Then $u_iv_i$ is the squared axis height and

$$
u_i-v_i=(t_{\rm last}-u_iv_i)/x_{\rm last}.
$$

As height increases, $u_i$ decreases strictly and $v_i$ increases strictly. The axis rows are $T^{k-i}(1+u_iT)$, while the last row is $\prod_i(1-v_iT)$. Expansion along the last row gives

$$
D_{k+1}=
\frac{\sum_{j=0}^k(u_1\cdots u_j)e_{k-j}(v_1,\ldots,v_k)}
{\prod_i(u_i+v_i)}.
$$

Reversing the $k$ rows gives a bidiagonal array. Deleting column $k-j$ leaves a triangular product of the first $j$ upper endpoints, with cofactor and last-row signs combining to the common denominator sign after row reversal. Each numerator prefix dominates any same-size subset product appearing with the complementary $v$ factors in the denominator. Thus C2 and C1 hold for this family for all $k$, strictly in C2 for $k\ge2$. With all points on the axis the rows are monomials in reverse order and $D=1$.

For $k=2$, write $u_1=b+d,u_2=b,v_1=i,v_2=j$. The cleared gap is $id>0$. This proves the triple assertion. For $k=3$, put

$$
u=(a+b+c,b+c,c),\qquad v=(d,d+e,d+e+f),
$$

with all six variables positive. Write $P_I$ for the numerator of the axis formula restricted to indices $I$. The axis-only face has determinant $1$. Cancelling denominators leaves

$$
P_{123}^2-P_{12}P_{13}P_{23}.
$$

`planar.py` expands this degree-six polynomial to 176 terms, with minimum coefficient 1 and maximum coefficient 36. This proves strictness when exactly three points are collinear.

## Convex quadruples

Label a convex quadrilateral cyclically. For each positively oriented triple $i,j,k$, the cyclic order of its six oriented endpoints is

$$
ji,\ ki,\ kj,\ ij,\ ik,\ jk.
$$

No two such endpoints can meet without collinearity, since their lines already intersect at a vertex. The order follows by checking an equilateral triangle and continuously deforming any oriented triangle to it. For convex labels all four increasing triples have the same sign; when point 4 lies inside triangle 123, only the sign of triple 134 reverses.

`verify_convex_c3.py` fixes endpoint `21` first and inserts unused symbols, retaining a prefix exactly when every restricted cyclic sublist has at most one descent in its prescribed cycle. This is necessary for every completion and sufficient at full length. The result is 16 convex orders and one interior order for distinct endpoints.

Set endpoint `21` at infinity, the next endpoint at zero, and each subsequent coordinate equal to the cumulative sum of successive gaps $g_1,\ldots,g_{10}$. Each finite lift occurs at most twice in $F$, so the total degree is at most 22. For the packed exponent bound one uses a sharper determinant-degree argument: every determinant term has total $T$-degree $\binom n2$ across its columns, and the infinity lift consumes one degree in every nonzero term containing it. Thus $F$ has gap degree 10, safely below radix 16.

The 16 convex gap supports range from 36,937 to 56,307 terms. Every coefficient is positive, with minimum 1. To include ideal ties, only disjoint edges can share an endpoint and only opposite sides can do so, since diagonals intersect. Each opposite pair shares at most one endpoint. Choose a cyclic relabelling with endpoint `21` untied, break remaining ties arbitrarily, and specialize every finite gap between disjoint edges to zero while setting all others to one. `planar.py` obtains 346680 for eight orders and 838296 for the other eight. At least one positive monomial therefore survives even simultaneous specialization, and it remains positive at the actual coordinates.

### Negative control

For the free interior endpoint order

```text
21 41 31 34 32 42 12 14 13 43 23 24
```

the same construction gives 43,924 coefficients, of which 7,672 are negative. The minimum coefficient is `-1662` and the maximum is `11830`. This falsifies coefficientwise positivity in free gaps. It is neither a negative evaluation nor a geometric counterexample: the missing constraints are precisely the incidences of the geodesics.

## Interior chart and angle bound

Let point 4 lie strictly inside triangle 123. Its three consecutive angles are in $(0,\pi)$ and sum to $2\pi$, since the three tangent rays are in no closed half-plane. Relabel so

$$
\gamma=\angle243\ge\alpha=\angle142\ge\beta=\angle143.
$$

Straighten endpoint `41` upward to infinity, put `14` at zero, reflect if necessary so point 2 is left of the axis, and scale to put endpoint `42` at $-1$. Write $(x_i,t_i)$ for the upper half-plane coordinates. Set $t_4=B$ and $t_1=HB$ with $H>1$. The opposite endpoint `24` is $B$. Write endpoint `43` as $L>0$ and endpoint `34` as $-A$, so $B=AL$.

At height $\sqrt B$, the angle from the upward vertical to a ray ending at finite nonzero $u$ has half-angle tangent $\sqrt B/|u|$. Hence

$$
L=\frac{\tan(\alpha/2)}{\tan(\beta/2)}\ge1,
\qquad
A=\tan(\alpha/2)\tan(\beta/2)>1.
$$

The second strict inequality follows from $\alpha+\beta>\pi$. Since $2\alpha+\beta\le2\pi$ and $\beta\le2\pi/3$,

$$
A\le\cot(\beta/4)\tan(\beta/2)=1+\sec(\beta/2)\le3.
$$

Thus $0<A-1\le2$, sharply, with upper equality for three equal angles. The largest-angle labelling matters: the lower bound $\gamma\ge120^\circ$ alone would not justify both comparisons.

The endpoint table uses lift $(1,u)$ except as indicated:

| pair $ij$ | endpoint $ij$ | endpoint $ji$ |
|---|---:|---:|
| 14 | $0$ | $\infty$ |
| 24 | $B$ | $-1$ |
| 34 | $-A$ | $L$ |
| 12 | $-1/V$, lift $(V,-1)$ | $HBV$ |
| 13 | $L/U$, lift $(U,L)$ | $-HAU$ |
| 23 | $Y$ | $-X$ |

To see that $U,V>1$, compare the two lines in the $(x,t)$ chart through point 2 with intercepts $HB>B$. Since $x_2<0$, the slope of line 12 is larger than that of line 42. The two lines intersect at an interior point where both satisfy $t>x^2$. At $x=0$ the first line is above the second, and at $x=-1<x_2$ it is below $x^2=1$. Thus $-1<12<0$. On the right, $0<x_3<L$ similarly gives $0<13<L$. Line 23 crosses $x=0$ above the boundary, so $X,Y>0$.

Define

$$
\begin{aligned}
P&=U(HBV^2-1-(B-1)V),&
R&=V(HAU^2-L-(A-L)U),\\
W&=P+R,&K&=(A-1)(L+1),\\
D&=KP-(B-1)W,&Z&=B\{W-UV(H-1)K\}.
\end{aligned}
$$

For instance $P/U=BV(HV-1)+(V-1)$ and $R/V=AU(HU-1)+L(U-1)$, both positive. Intersecting the two lines at each vertex and writing $C=BUV(H-1)$ gives

$$
x_2=-C/P,\qquad t_2=B+(B-1)x_2,
$$

$$
x_3=C/R,\qquad t_3=B+(L-A)x_3.
$$

The line through these two points has slope $[(L-A)P+(B-1)R]/W$ and intercept $B-CK/W$. Comparing it with $t=(Y-X)x+XY$ gives the exact concurrence relations

$$
X-Y=D/W,\qquad XY=Z/W.
$$

As a rational cross-check, take $A=H=2$ and $U=V=L=3$. In $(x,t)$ coordinates the four points are

$$
(0,12),\quad(-9/46,231/46),\quad(1/2,13/2),\quad(0,6),
$$

giving $X=3/2$ and $Y=29/8$. Both the Klein calculation and the endpoint table give $D_4=455211/406679$. The squared C3 gap is

$$
473438367782266001832/2104086721490944718437.
$$

`verify_hyp_atiyah_sutcliffe.py` reproduces this exactly with Gaussian rationals.

## The 2,019,607-term lower bound

Use variables

$$
(a,h,u,v,\lambda)=(A-1,H-1,U-1,V-1,L-1).
$$

Form $F$ as above; it has bidegree at most $(2,2)$ in $X,Y$. In $W^2F$, substitute $X=Y+D/W$ and reduce using $WY^2=Z-DY$. Equivalently, the entries of this matrix are the replacements for $W^2X^iY^j$ in increasing row $i$ and column $j$ from 0 to 2:

$$
\begin{pmatrix}
W^2&W^2Y&WZ-WDY\\
WD+W^2Y&WZ&WZY\\
D^2+WZ+WDY&ZD+WZY&Z^2
\end{pmatrix}.
$$

Collect $W^2F=h_0+h_1Y$. The generator reports 58,283 terms before reduction and 53,313 in $h_1$, with minimum coefficient 1 and multidegree $(10,6,8,8,10)$ in $(a,h,u,v,\lambda)$. The sign-deciding polynomial is

$$
Q=h_1(Zh_1+Dh_0)-h_0(Wh_0)
  =W(h_1Y+h_0)(h_1X-h_0).
$$

This is a lower-bound calculation for $Q$, not coefficientwise positivity of $F$. If $h_0\ge0$, the slope suffices once $h_1>0$. If $h_0<0$, the second factor is positive and $Q>0$ forces the first factor positive. A nonnegative slope suffices in either case. In fact $h_1\ge0$ and $Q>0$ imply $h_1>0$, since at zero slope $Q=-Wh_0^2\le0$.

Write

$$
Q=\sum_{k=0}^{25}\sum_\eta q_{k,\eta}a^k(h,u,v,\lambda)^\eta.
$$

For each $\eta$ independently define

$$
b_{26,\eta}=0,\qquad
b_{k,\eta}=q_{k,\eta}+2\min(0,b_{k+1,\eta})\quad(k=25,\ldots,0).
$$

The exact lower polynomial is

$$
Q_{\rm low}=\sum_\eta(h,u,v,\lambda)^\eta
\left(b_{0,\eta}+\sum_{k=1}^{25}\max(0,b_{k,\eta})a^k\right).
$$

For $c<0$ and $0\le a\le2$, $ca^k\ge2ca^{k-1}$ for $k\ge1$. Descending induction proves $Q\ge Q_{\rm low}$. The verified counts are:

| polynomial | nonzero terms | negative coefficients | positive terms independent of $\lambda$ |
|---|---:|---:|---:|
| $Q$ | 2,036,114 | 16,295 | uncounted |
| $Q_{\rm low}$ | **2,019,607** | **0** | **100,510** |

Since $a,h,u,v>0$ and $\lambda\ge0$, the $\lambda$-independent positive terms ensure strict positivity even when $L=1$. This proves $F>0$ throughout the interior case and completes the theorem.

The integer arithmetic is explicit. The Python generator uses unbounded integers and checks exponent sums below radix 64 before multiplication. It emits the four factors

$$
h_1,\qquad Zh_1+Dh_0,\qquad -h_0,\qquad Wh_0
$$

in that order. The C++ convolution checks mixed-radix degree sums below $(26,16,20,20,26)$, input exhaustion and each factor's coefficient $\ell_1$ norm below $2^{50}$. The two products therefore have norm below $2^{101}$ even under partial accumulation. Each of 25 transfer levels at most doubles that bound, giving a signed 128-bit safety bound below $2^{126}$. The final scan rejects any negative residual coefficient and requires support independent of $\lambda$.

## Prior art and scope

| Source | What it already supplies | Relationship to this study |
|---|---|---|
| Svrtan, 2014, [slides 7–8](https://www.mat.univie.ac.at/~slc/s/s73vortrag/svrtan.pdf#page=7) | The hyperbolic triple inequality, equality condition and factorization. | The triple result is prior art and is not claimed as new here. |
| Svrtan, 2014, [slide 5](https://www.mat.univie.ac.at/~slc/s/s73vortrag/svrtan.pdf#page=5) | A distinction between the Euclidean theorem and work on a planar hyperbolic determinant formula. | It warns against treating the planar four-point question as obviously unsettled; this study documents its own exact certificate and scope. |
| Svrtan–Urbiha, [Section 1.2](https://crocodays.grad.hr/proc_ccd2/svrtan_final.pdf) | Hyperbolic almost-collinear C2 material. | Related background, not the planar quadruple C3 certificate. |
| Malkoun, [arXiv:1909.00571](https://arxiv.org/abs/1909.00571) | Convex coplanar C2. | Weaker than the full planar C3 chain in the present theorem. |
| Lyu–Ma–Tan–Zhang, [Zenodo record](https://zenodo.org/records/23189211) | Four-point C1, including spatial cases, and discussion of a problem in an earlier proof. | Different conjecture level and quantifier scope. |
| Tarłowski's [challenge file](https://github.com/tomasztarlowski/atiyah-sutcliffe-counterexamples/blob/6240556d8c00507a36dcc2083ce8a2d22ca21701/Challenge.lean) | Statement templates, an existential $D_3>1$ witness, C3 violations at five planar and spatial points, hyperbolic C1/C2 failures at 26 points and a symplectic rank-18 witness. | These are different quantifiers or sizes. The file supplies useful definitions; omission of a four-point planar C3 theorem there does not establish priority. |

The exact planar four-point certificate is a candidate for independent review, not a demonstrated worldwide first proof. No stronger novelty claim is made. Noncoplanar quadruples remain outside the theorem.

## What the Lean file proves

`HypAtiyahSutcliffe.lean` is a Pure-Init Lean 4.36.0 module. It kernel-checks the natural-number gap behind the three-point axis inequality, strictness, axis equality, symbolic edge cancellation, coefficient monotonicity, the downward transfer inequality, positivity of dominated combinations and the decisive quadratic branch. It does **not** prove the geometric normalization, the order coverage, or the full polynomial certificate inside Lean.

Every theorem declaration in `axioms.txt` has a literal `[]` axiom list; there are no added axioms, no `sorry`, and no external Lean dependency.

## Reproduction

From this directory:

```bash
python3 -I -B verify_hyp_atiyah_sutcliffe.py
python3 -I -O -B verify_hyp_atiyah_sutcliffe.py
python3 -I -B -W error verify_hyp_atiyah_sutcliffe.py

python3 -I -B verify_convex_c3.py
python3 -I -B planar.py
python3 -I -B reduce.py

python3 -I -B interior2.py > factors.dat
c++ -std=c++17 -O3 conv.cpp -o conv
./conv < factors.dat

LAKE_SERIAL=1 flock /tmp/lean_build.lock lean HypAtiyahSutcliffe.lean
LAKE_SERIAL=1 flock /tmp/lean_build.lock lake build
LEAN_PATH="$PWD/.lake/build/lib/lean" LAKE_SERIAL=1 flock /tmp/lean_build.lock lean CheckAxioms.lean
LAKE_SERIAL=1 flock /tmp/lean_build.lock lake env leanchecker --fresh HypAtiyahSutcliffe
```

`factors.dat` and the compiled `conv` binary are generated artefacts and are deliberately not committed. Expected certificate output is:

```text
norm polynomial support 2036114 negative 16295
lower bound support 2019607 negative 0, L-independent 100510 PASS
```

The convex script prints the free interior control with minimum `-1662`. For a compiler-safety smoke test rather than the full calculation:

```bash
c++ -std=c++17 -O2 -Wall -Wextra -fsanitize=address,undefined conv.cpp -o conv_san
printf '1\n0 0 0 0 0 1\n1\n0 0 0 0 0 1\n1\n0 0 0 0 0 1\n1\n0 0 0 0 0 1\n' | ./conv_san
```

All verifier Python files use only the standard library and deterministic arithmetic. `verify_hyp_atiyah_sutcliffe.py` uses exact Gaussian rationals when discriminants are square and outward dyadic intervals at 384 bits otherwise. It also checks the known negative five-point control and the 26-point opposite-sign samples without inferring any general result at sizes 5–25.

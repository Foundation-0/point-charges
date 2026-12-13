# What the cover certifies

## A compact search region

Take any distinct sites $a_k$ with $q_k>0$. Write $y_k=x-a_k$, $r_k=|y_k|$ and $E=\sum q_k y_k/r_k^3$ away from the sites. At a zero, $x$ is a convex combination of the sites with weights proportional to $q_k/r_k^3$. Equivalently, a strictly separating normal $d$ makes every term of $d\cdot E$ positive. Such a normal exists outside the hull. The vector from the nearest hull point to $x$ works by minimising squared distance along segments. Strictness and finiteness let us perturb it to a rational vector and clear denominators. In the planar case $zE_z=z^2\sum q_k/r_k^3>0$ off the plane.

On any sphere enclosing the sites, centred at the origin, $x\cdot E>0$ by taking $d=x$. Thus the field on a sufficiently large sphere has degree one by straight-line homotopy to the radial field. The sites in [cover.py](cover.py) lie strictly inside $[-1,1]^3$, so the six signed axes already suffice outside that cube. The determinant of the three edges from the first site is $10881670271143/20000000000000$, so there is no planar reduction.

Choose rational $b_{kj}>0$ with $b_{kj}^2\le |a_k-a_j|^2$. One can halve a rational $R$ below the smallest $b_{kj}$ until

$$
\frac{q_k}{R^2}>\sum_{j\ne k}\frac{q_j}{(b_{kj}-R)^2}.
$$

The left side diverges as $R$ decreases. Inside the punctured closed ball the central term has at least that magnitude and the other terms together have at most the right side. The field points out across its boundary. For these data $b_{kj}=3/4$ and $R=1/8$ work simultaneously. The inequalities and positivity are affine in the charges, so checking both ends of the parameter interval suffices. The four local degrees are each $+1$. By additivity the equilibria have total field index $1-4=-3$.

## Keeping the cancellation

For one summand $f(y)=y/|y|^3$, set $r=|y|$, $n=y/r$. Then

$$
Df=\frac{r^2 I-3yy^T}{r^5},\qquad
r^4D^2f[v,v]=(15c^2-3)n-6cv
$$

for unit $v$ and $c=n\cdot v$. The squared length on the right is $9-18c^2+45c^4\le36$. Polarisation with $v+w$ and $v-w$ gives the same norm bound 6 for mixed unit directions.

On a cube of centre $p$ and half-width $h$ in physical units take $L\ge\sum q_k/\min_{\rm cube} r_k^4$. For $|\delta|_\infty\le h$ Taylor's theorem gives

$$
|E(p+\delta)-E(p)-DE(p)\delta|_\infty\le 9h^2 L,\qquad
\|DE(p+\delta)-DE(p)\|_\infty\le 18h L .
$$

The first estimate uses $|\delta|_2^2\le3h^2$. In the second estimate there is one factor $\sqrt3$ for each of the two input vectors. The matrix norm is the maximum absolute row sum.

Let $F,J$ approximate $E(p),DE(p)$ with entrywise errors at most $e_f,e_j$. For an integer direction $d$ the strict test is

$$
|d^TF|> h\|d^TJ\|_1+\|d\|_1(e_f+3he_j+9h^2L).
$$

Choosing the sign of $d$ to make the centre projection positive gives a positive lower bound everywhere in the cube. Summing the central Jacobians **before** taking absolute values matters here. In addition to the coordinate directions, rows of the adjugate of the symmetric $J$ cancel two of the three linear coefficients. Even a rounded direction works if it passes the full inequality.

### Integer units

In `jet`, coordinates and charges are integers in units $1/S$ with $S=10^{30}$. For one site let $y$ be the integer displacement, $s=y^Ty$, $r=\lfloor\sqrt{s}\rfloor$, $N=q_{\rm int} S^5$. Use

$$
B=\left\lfloor\frac{N}{s^2(r+1)}\right\rfloor,\qquad
B\le\frac{N}{s^2\sqrt{s}}<B+\lfloor B/r\rfloor+2.
$$

The upper bound follows by expanding $(B+1)(r+1)$ and using $B+1\le(\lfloor B/r\rfloor+1)r$. Multiply this bracket by $sy$ for the field and $sI-3yy^T$ for the derivative. The units are $S^{-4}$ and $S^{-3}$ respectively. Every derivative numerator has magnitude at most $2s$. The minimum squared distance in grid units is $m=\sum_i\max(|y_i|-h_{\rm int},0)^2$. Split when $m=0$. Otherwise rounding $q_{\rm int} S^4/m^2$ up gives the contribution to $L$ in units $S^{-1}$. This accounts for the powers of $S$ in `remainder` and `local`.

The C replay uses a separate grid $2048\cdot10^{10}$ for dyadic centres and $10^{14}$ for interval endpoints. It rounds divisions down or up, encloses $r$ by integer square roots and evaluates $q/r^3$ and $Df$ directly. A lower bound on $m$ and caps on intermediate values keep signed 128-bit products in range. The extra cube-root probes verify $dk^3\le n<d(k+1)^3$. No cube root is needed to evaluate the Coulomb field.

## Local uniqueness and the complement

On each proposed cube write $C=J^{-1}$. The check is

$$
\max_i\sup_{x\ {\rm in\ cube}}\left(\frac{|(CE(p))_i|}{h}+\sum_j|(I-CDE(x))_{ij}|\right)<1/2.
$$

The left side bounds the image radius divided by $h$ and the contraction factor. The Python calculation clears $\det J$ using the adjugate. C uses a rational symmetric matrix with zero trace near the interval midpoint and encloses each row separately.

Hence $x\mapsto x-CE(x)$ is a contraction into the half cube. Its unique fixed point is a zero with Euclidean distance at most $\sqrt3h/2<h$ from the centre. This proves existence in each claimed ball and uniqueness on the **entire** larger cube. The balls are disjoint. At every point in the cube the straight segment from $J$ to $DE(x)$ stays invertible since the preconditioned difference from identity has norm less than one. Its determinant therefore keeps the sign of $\det J$. The exact trace vanishes term by term. A real symmetric non-singular matrix of trace zero has both signs among its eigenvalues. Negative determinant means one negative eigenvalue, positive determinant means two.

[eleven.oct](eleven.oct) is one line of preorder digits followed by a newline. A `0` splits into all eight closed children, high coordinates first, $z$ changing fastest. Digits `1` to `3` select axes and `4` to `6` select cofactor rows in $x,y,z$ order. A `7` means the farthest corner lies inside a charge shield. An `8` requires containment in a verified uniqueness cube. For this last case the image bound excludes any additional zeros even in the part of the cube outside its Euclidean ball. The reader reconstructs every box from the root, checks every leaf and requires end of input. Closed faces leave no gaps.

## The continuous parameter

For a **fixed** spatial box the field is affine along the charge interpolation. Map the whole parameter interval to $0\le s\le U=2^{50}$. If a projected field is in $[f-a,f+a]$ at the left endpoint and $[g-b,g+b]$ at the right endpoint, a zero requires

$$
(U-s)(f-a)+s(g-b)\le0,\qquad
(U-s)(-f-a)+s(-g-b)\le0 .
$$

Intersect these half-lines, rounding the lower endpoint down and the upper endpoint up. This encloses real parameters between grid points. `path_box` applies the test first on axes and then with fixed cofactor directions chosen from the surviving midpoint. An empty intersection excludes any zero.

For a surviving interval $[l,u]$ take the interpolated central matrix at $\lfloor(l+u)/2\rfloor$ rounded down entrywise, called $C$ here. Bound $\|DE-C\|_\infty$ by adding the following in Jacobian units.

* Three times the larger endpoint entry error, plus three units for rounding the midpoint row.
* The row norm of the difference of the endpoint matrices times $\lceil(u-l)/2\rceil/U$, rounded up.
* The spatial bound $18hL$ with the interpolated curvature bound at $u$. Each charge is non-decreasing in this parameter.

If this sum times $\|\operatorname{adj} C\|_\infty$ is smaller than $|\det C|$, every possible zero there is regular. Otherwise the box must split or its entire surviving product must fit in a certified chart. In particular a regular leaf on this second tree may contain equilibria.

### The four exceptional charts

In [folds.py](folds.py), let $s$ now denote displacement in one chosen spatial coordinate $x_p$. Replace that column of $DE$ by $E_t$ to form $A$. On $|s|\le h=10^{-6}$ the other coordinates and $t$ lie in a box of half-width $3h$. Uniform Krawczyk inclusion for the three unknowns proves a unique graph over the entire closed interval. The interval determinant of $A$ excludes zero. Thus the graph is smooth and Cramer's rule gives $t'=-\det(DE)/\det A$. Differentiating a second time gives $A u''=-D^2 E[(x',t'),(x',t')]$, where $u$ is the vector of the three unknowns. The mixed terms use the charge derivative and $E_{tt}=0$.

A second contraction at $s=0$ encloses the three unknowns within $r=10^{-18}$ of the proposed centre and yields $|t'(0)|<\epsilon=10^{-15}$. Let $d$ be the certified sign of $t''$ and $g(s)=d(t(s)-t_{\rm centre})$. The interval evaluation gives $g''>1$ throughout. Hence the unique minimum lies in $|s|<\epsilon$, with value between $-r-\epsilon^2/2$ and $r$. Both endpoints exceed $h^2/4$ since $-r-\epsilon h+h^2/2>h^2/4$. This proves one fold in each chart and the reported parameter enclosure of radius $2r$. At level $h^2/4$ there are two solutions with opposite determinant signs and at $-h^2/4$ there are none.

The shields and hull give a common compact region. Around every regular zero the implicit function theorem gives one local branch. Compactness rules out an additional branch appearing elsewhere without a limiting zero. Thus only the four certified folds change the count, each by two. At the critical parameter itself the colliding pair gives one degenerate point.

## A regular tetrahedron as a second control

Take the four sign triples with product $+1$ and equal weights. At a zero the positive barycentric coordinates $\lambda_i$ are proportional to $r_i^{-3}$. Since $a_i\cdot x=4\lambda_i-1$, the squared distances are $|x|^2+5-8\lambda_i$. The strictly convex function $\lambda^{-2/3}$ meets an affine function at most twice. Thus either all four coordinates agree or there are two distinct values.

Up to symmetry the two-pair case gives $x=(s,0,0)$ with $|s|<1$. Squaring the weight ratio and clearing denominators gives $8s^3(7-2s^2-s^4)=0$, forcing $s=0$. A singleton and a triple give $x=s(1,1,1)$ with $-1/3<s<1$. Now the condition is $s^2 P(s)=0$ where

$$
P(s)=-360-224s+720s^2-864s^3+216s^4 .
$$

Put $s=(3u-1)/(3u+3)$ with $u>0$. Then $(3u+3)^4P(s)=-13824(1+12u+12u^2+8u^3+3u^4)<0$. The identities in `regular` are checked at nine distinct integers, more than the maximum degree eight. This leaves only the centre, where direct summation gives $E=0$ and $DE=0$.

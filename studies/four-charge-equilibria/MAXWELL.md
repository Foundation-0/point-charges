# What a flat equilibrium can split into

Consider four positive **fixed** sources in three-space,
$V(x)=\sum_i q_i/|x-a_i|$. A flat point has $\nabla V=0$ and $D^2V=0$.
The [earlier search](https://github.com/Foundation-0/point-charges/blob/da0aaa4f44780e27eef1ca44d80f4d743592095a/results/2026-11-15-four-charges-eleven.md)
parametrised these configurations, computed local multiplicity 11 at the
regular tetrahedron and asked what happens when the cubic is singular.

**Results.** At any flat point the projectivised cubic has $k\le3$ singularities.
All are real ordinary nodes, even when counted over the complex numbers.
The local complex multiplicity of the field zero is $8+k$ and the local
real degree of the **gradient** is $k$. All four values occur. In particular,
under small perturbations at most eleven equilibria can originate at one
flat point. The assertion about degree zero in the earlier heuristic needs
the smooth-cubic hypothesis.

In an open neighbourhood of the equal-charge regular tetrahedron, **eleven
is a sharp global upper bound**. For nearby flat configurations there are
exactly $3-k$ other equilibria, all simple of Morse index two. An explicit
one-parameter perturbation below gives exactly eleven simple equilibria.
The same argument gives exact counts along asymmetric paths. No global
bound for arbitrary site and charge data follows.

[Shiva Kintali](https://shivakintali.github.io/papers/Maxwell4.pdf) already
proved the eleven-point lower bound by lowering the apex charge of a
trigonal pyramid, with eight local zeros for a fixed height above the
regular value and at least three others by degree. See also his
[larger study](https://shivakintali.github.io/papers/Maxwell-Lower-Bounds.pdf).
The new questions here concern the singular cubic, an upper bound and
the exact count as the shape and the charges vary together.

## Equilibrium and the determinant before imposing flatness

For a tetrahedron with an interior test point $x$ let $\mu_i$ be its
barycentric coordinates, $v_i=a_i-x$, $R_i=v_i\cdot v_i$, $G_{ij}=v_i\cdot v_j$
and $L=\sum q_i R_i^{-3/2}$. Equilibrium is equivalent to
$q_i=L\mu_i R_i^{3/2}$ by affine independence. Every equilibrium is interior.
The normalised Hessian is $3M-I$, with $M=\sum_i\mu_i v_i v_i^T/R_i$ of trace one.
By the minors formula for a Gram matrix,

```math
\det(H/L)=2-9\sum_{i<j}\frac{\mu_i\mu_j(R_iR_j-G_{ij}^2)}{R_iR_j}
+27\frac{(6\mathcal V)^2\prod_i\mu_i}{\prod_i R_i}\sum_i\mu_i R_i ,
```

where $\mathcal V$ is tetrahedron volume. Indeed the triple product omitting
$i$ has square $(6\mathcal V)^2\mu_i^2$. All Gram entries use squared distances,
$2G_{ij}=R_i+R_j-r_{ij}^2$. After clearing $\prod R_i$ this is a polynomial
test. Negative determinant gives index one, positive gives index two, and at
zero the trace forces either one zero eigenvalue or the zero matrix.
For planar sites the normal eigenvalue is $-L$, excluding flatness.

## Coordinates and Taylor coefficients

Translate a flat point to zero. Write $y_i=a_i/|a_i|^2$ and normalise
$V(0)=1$, so $t_i=q_i/|a_i|>0$ sum to one. Rescale lengths (and charges
together) to make $\sum t_i|y_i|^2=3$. Then

```math
\sum t_i y_i=0,\quad \sum t_i y_i y_i^T=I,\quad
y_i\cdot y_j=\delta_{ij}/t_i-1 .
```

Indeed the first two equations are the gradient and Hessian conditions.
The matrix with columns $\sqrt{t_i}(1,y_i)^T$ is orthogonal, proving the
last equation and the converse. Given any positive $t$ of sum one, orthogonal
completion gives this frame, uniquely up to an orthogonal map and locally
analytically in $t$. Take $a_i=y_i/|y_i|^2$, $q_i=t_i/|y_i|$.
These are the coordinates of [the earlier parametrisation](https://github.com/Foundation-0/point-charges/blob/da0aaa4f44780e27eef1ca44d80f4d743592095a/explore/four_eleven/flat_param.py)
with $t_i=n_i^2$. They also give uniqueness of the flat shape with a marked
flat point for any prescribed positive charge ratios. Invert
$t^{3/2}/\sqrt{1-t}$ on $(0,1)$ for each scaled charge. The sum of inverses
increases continuously from zero to four.

Use $z_i=y_i\cdot x$, $d_i=1/t_i-1$, $S=\sum z_i$ and
$\langle f\rangle=\sum_i t_i f_i$. The map to $z$ identifies three-space
isometrically with $\langle z\rangle=0$ in the weighted metric. Write
$R=\langle z^2\rangle$. Complexify bilinearly. Expanding
$V=\sum t_i(1-2z_i+d_i R)^{-1/2}=1+C+F+O(|x|^5)$ gives

```math
2C=5\langle z^3\rangle-3RS,\qquad
8F=35\langle z^4\rangle-30R\langle d z^2\rangle+3R^2\langle d^2\rangle .
```

## All singular directions are real, nodal and transverse to the quartic

At a projective singularity the differential of $C$ vanishes on the
weighted mean-zero space. The four components of its weighted gradient are
equal. Taking their weighted mean fixes that constant, giving

```math
5z_i^2-2Sz_i=R(1+1/t_i).
```

If $R=0$, each $z_i$ is zero or $2S/5$, impossible by the mean condition
and positivity. Normalise $R=1$ and write $b_i=5z_i-S$. Then
$b_i^2=S^2+5(1+1/t_i)$ and $\langle b\rangle=-S$. If $S$ is nonreal, each
$|\Im b_i|<|\Im S|$, a contradiction. Indeed adding a positive real number
to $S^2$ strictly decreases $|S^2|-\Re(S^2)$ when this quantity is positive,
until it reaches zero. Thus $S,z,b$ are real and no $b_i$ vanishes.

The transverse plane is $T=\{1,z\}^\perp$ in the weighted metric.
The Hessian of $C$ on it is $3\langle b\,h^2\rangle$ as a quadratic form.
It has trace zero by harmonicity and the radial kernel. It cannot vanish
identically. Otherwise multiplication by $b$ would take $T$ onto
$\mathrm{span}(1,z)$, so $1/b\in T$. But then both
$\langle 1/b\rangle$ and $\langle z/b\rangle$ would vanish, contrary to
$5z=b+S$. Thus the transverse eigenvalues have opposite signs and the
singularity is an ordinary node. The cubic is reduced since every singularity
is isolated. There are at most three nodes. A line joining any two must be
a component by restriction of a cubic to the line. A line component can
contain at most two nodes, at its intersections with the residual conic.
Four nodes would therefore force six line components.

Substitute $d=5z^2-2Sz-2$ in the quartic. Using $C=0$ and
$\langle(z^2-1-\langle z^3\rangle z)^2\rangle\ge0$ yields

```math
8F=-40\langle z^4\rangle+12(1+S^2)
\le -28-\frac{12}{5}S^2<0 .
```

This strict sign controls both the splitting and the index.

## Counting the local branches

Near a unit representative $n$ of a node use $x=r(n+w)$ with $w\perp n$,
allowing signed or complex $r$. Divide the gradient by $r^2$ and continue to
$r=0$. Its two transverse equations have invertible derivative in $w$.
After solving them, the remaining scalar equation has derivative $4F(n)<0$
in $r$ at the node, since $D^2C(n)n=0$. Thus there is exactly one solution
in this chart for every nearby flat parameter, real for real parameters.
It lies on $r=0$ exactly when the node persists. A nonzero solution has
index two. The transverse Hessian has opposite signs by continuity after
division by $r$, and with
$g(r)=n\cdot\nabla V(r(n+w(r)))/r^2$ the remaining Schur complement
is $r^2g'(r)<0$. Indeed the transverse gradient vanishes on the solved
curve, so differentiating the potential twice along it at a critical
point computes that complement.

This also proves isolation over the complex numbers. Any sequence of other
zeros tending to the centre would have a limiting projective direction by
compactness. The divided gradient forces that direction to be a node,
contradicting uniqueness in its chart. The same compactness argument accounts
for every nearby zero under flat perturbation.

Smooth cubics occur densely in the flat family. To see this take the regular
frame with $t_i=1/4$ and rows $y_i=(+++),(+--),(-+-),(--+)$ of signs
representing $\pm1$. Here $C=15x_1x_2x_3$ and the three nodes are the axes.
At each axis $n$ the remaining scalar equation at $r=0$ has differential
$3\sum_i \dot t_i (y_i\cdot n)$ with respect to $t$. Indeed at that axis
$z_i=\pm1$ and differentiating $\langle z\rangle=0$ gives
$\sum\dot z_i=-4\sum\dot t_i z_i$. Substitution in $2C$ gives
$\dot C=\sum\dot t_i z_i$, and the transverse correction drops out.
These three differentials are independent on $\sum\dot t_i=0$. Hence
locally the three node equations are analytic coordinates, so every
$k=0,1,2,3$ occurs. Elsewhere, write $C$ in three coordinates by eliminating
$z_4$ using the mean condition. Its discriminant is rational in $t$ and is
not identically zero by this example.

For a smooth projective cubic, its three quadratic partials have only
the origin as common zero. They have local intersection multiplicity eight
by Bézout (equivalently the complete intersection has Hilbert series
$(1+s)^3$). Higher terms preserve that multiplicity by homotopy on a small
complex sphere, since the quadratic gradient is bounded away from zero
on the unit sphere. The real degree is zero since the leading gradient is
even on the two-sphere. Now perturb a flat parameter with $k$ nodes within
the flat family to a smooth cubic. The central zero contributes eight,
and the charts give precisely $k$ other simple zeros, each of real degree
$+1$. Conservation of local complex multiplicity and real degree gives
$8+k$ and $k$. This is also the nodal case of the
[superisolated singularity formula](https://www.persee.fr/doc/cras_0764-4442_1995_num_321_11_26433).
The chart proof keeps track of the real signs.

## From the local count to a neighbourhood theorem

The regular tetrahedron with equal charges has no other equilibrium. Use
unit edge length and barycentrics $\mu_i$. The squared distances are
$A-\mu_i$, $A=(1+\sum\mu_i^2)/2$. The function $u(A-u)^{3/2}$ has one
turning point on $(0,A)$, so equal charges allow at most two coordinate
values. Suppose the larger occurs $m$ times and their ratio is $x^3>1$.
Put $D=mx^3+4-m$. The small coordinate is $1/D$, the large one $x^3/D$.
The small-coordinate distance is $x$ times the large-coordinate distance.
Taking the difference of squares gives

```math
(x+1)(D^2+mx^6+4-m-2x^3 D)-2(x^2+x+1)D=0.
```

For $m=1,2,3$ respectively the left sides factor as

```math
\begin{aligned}
&-2(x-1)(x^4+2x^3+3x^2+6x+3),\\
&2(x-1)^2(x+1)(x^4+2x^3+x^2+2x+1),\\
&2x^2(x-1)(3x^4+6x^3+3x^2+2x+1).
\end{aligned}
```

None vanishes. For nearby data, convex-hull confinement and uniform dominance
of each charge near its site give a common compact region avoiding the
sites. Hence all equilibria tend to the centre as the data tend to regular.
Use a small complex ball about the centre where the chosen square-root
branches stay analytic. No zeros occur on its boundary for small
perturbations. The complex zero set inside is compact and therefore finite
by the maximum principle for analytic sets. Conservation of multiplicity
then bounds the number of distinct real zeros. Thus eleven is a global bound
for every sufficiently small perturbation. For flat perturbations the three
charts give exactly $3-k$ others. In particular the proposed route via five
other equilibria at a flat configuration cannot work in this neighbourhood.

## A sign rule for three-scale splittings

Write $Y_i$ for the four regular sign vectors above. Fix real three-vectors
$c,b$ with every coordinate nonzero. For small $\epsilon>0$ take

```math
t_i=(1+\epsilon Y_i\cdot c)/4,\qquad
q_i=\frac{t_i-\epsilon^5 (Y_i\cdot b)/4}{|y_i|}.
```

Here $y_i$ is any analytic flat frame continuing $Y_i$ at those $t_i$, and the
sites are still $y_i/|y_i|^2$. The exact total number of equilibria is

```math
N=3+2\,\#\{j:c_j b_j>0\}+2\,\mathbf{1}_{b_1b_2b_3>0}.
```

All are simple. In particular every odd number from 3 through 11 occurs.
Taking $c=(1,2,4)$ and $b=(1,1,1)$ gives eleven, with no equal edges.
Indeed the squared distances are $r_i^2+r_j^2+2r_i^2r_j^2$ where
$r_i^2=t_i/(1-t_i)$. Their first derivatives at zero are a common positive
multiple of the six distinct values $\pm 2c_j$.

The change in gradient is $-\epsilon^5(b+O(\epsilon)+O(|x|))$, using
$\sum Y_i Y_i^T=4I$. The flat cubic values at the positive coordinate axes
are $\epsilon c_j+O(\epsilon^2)$ by the node differentials above.
The regular axial quartic is $-7/2$.

* At $x=\epsilon^{5/2}u$ divide the gradient by $\epsilon^5$. Its limit is
  $15(u_2u_3,u_1u_3,u_1u_2)-b$. There are two simple complex zeros,
  real exactly when $b_1b_2b_3>0$, since $u_1^2=b_2b_3/(15 b_1)$
  and the other coordinates then follow. The Jacobian determinant is
  $2\cdot15^3 u_1u_2u_3\ne0$.
* On each axis $n=e_j$ use the chart above with $r=\epsilon^2 s$ and $s$
  near a nonzero constant. After division by $r^2$ the transverse solution
  has $w=O(\epsilon)$. The remaining equation divided by $\epsilon$ limits
  to $3c_j-b_j/s^2=0$, with two simple roots, real exactly for $c_j b_j>0$.
* With $r=\epsilon s$ the same procedure gives $3c_j-14s=0$, one simple
  real root per axis.

The limits are analytic after rescaling (use $\sqrt\epsilon$ in the first).
In the axial projections the regular cubic gradient error from $w$ is quadratic
because its Hessian kills the axis. These facts justify division by
$\epsilon$ after transverse elimination. The implicit function theorem gives
$2+6+3=11$ distinct simple complex zeros, exhausting the local multiplicity.
Conjugation and uniqueness preserve reality of the real branches. Counting
them gives the formula, with $(N-3)/2$ of index one and $(N+3)/2$ of index
two by degree three and zero trace. This is an existence result for all
sufficiently small parameters, with no explicit radius claimed.

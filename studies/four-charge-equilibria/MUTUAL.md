# Four free charges have at most one equilibrium shape

Let $q_1,\ldots,q_4$ be nonzero real numbers, with fixed labels. Take the energy
$U=\sum_{i<j} q_i q_j/r_{ij}$ at distinct points $p_i$ in the plane or in space.
We require **every** force to vanish. In particular this question differs from
counting the zeros of a field made by four fixed sources.

**Result.** Up to translations, orthogonal maps and positive scaling there is
either one equilibrium or none. Every equilibrium spans a plane. The inertia
(positive, negative, zero) of the full energy Hessian is $(2,2,4)$ in the
plane and $(3,2,7)$ in space. Thus its only null directions are infinitesimal
similarities. Both the convex and the one-interior-point cases occur.

## An existence test

Choose the common sign of the charges so their sum is positive. Reject zero
sum and equal signs. There is exactly one $s>0$ for which

```math
t_i=\frac{2s q_i}{\sqrt{4+s^2 q_i^2}+s q_i},\qquad
\sum_i t_i^2=1 .
```

Accept exactly when $\sum_i t_i=1$. Indeed $t\mapsto t/\sqrt{1-t}$ strictly
increases from $-\infty$ to $+\infty$ on $t<1$, with the displayed inverse.
Each $|t_i|$ increases from zero with $s$, and one tends to infinity.
This is an algebraic test, with no approximate equality intended. One can
equivalently impose $t_i^2=s^2q_i^2(1-t_i)$ and $t_i q_i>0$.

Put $u_i=1-t_i$. For prescribed distances require, in addition, one common
value of $r_{ij}^2 u_i u_j$ on all six edges. The three products of distances
on opposite edges must therefore agree. Conversely, given positive distances
with those three products equal, write $r_{ij}^{-2}=b_i b_j$ with $b_i>0$
(recover $b_i=r_{jk}/(r_{ij}r_{ik})$). Take $u_i=3b_i/\sum b_j$,
$t_i=1-u_i$. Check $\sum t_i^2=1$, no $t_i=0$, and proportionality of
$q_i$ to $t_i/\sqrt{u_i}$ up to either common sign. With free magnitudes the
sign test alone in place of proportionality suffices.

## Derivation and realisation

A tetrahedron fails at any vertex by independence of its three incident
vectors. On a line order the points and divide the forces by their own charges.
The skew matrix with upper entries $r_{ij}^{-2}$ would have a nonzero kernel.
Its Pfaffian is
$(r_{12}r_{34})^{-2}-(r_{13}r_{24})^{-2}+(r_{14}r_{23})^{-2}>0$.

For a planar spanning configuration let $P$ have rows $p_i^T$ and $e$ be
the all-ones vector. The Laplacian with weights $w_{ij}=q_iq_j/r_{ij}^3$
kills $e$ and the coordinate columns of $P$. Its rank is one. If $a$ spans
the affine dependence, then $w_{ij}=c a_i a_j$ for $i\ne j$. No entry vanishes,
and multiplying around a triangle shows $c>0$. Hence the distances factor as
above. Rescale lengths so the squared distance matrix is
$D=\mathrm{diag}(1/u)(ee^T-I)\mathrm{diag}(1/u)$ with $\sum u_i=3$. Then

```math
D^{-1}=uu^T/3-\mathrm{diag}(u_i^2),\qquad
\alpha=D^{-1}e=(u_i t_i)_i .
```

Since $Da$ is constant by expanding squared distances, $a$ is proportional to
$\alpha$. Thus $\sum\alpha_i=0$, equivalent to $\sum t_i^2=\sum t_i=1$.
The weights now give $q_i\propto t_i/\sqrt{u_i}$, whose entries sum to
more than one before multiplication by the common factor, since each
$t_i/\sqrt{1-t_i}>t_i$. This justifies the sign choice in the test.

Conversely, for $e^T x=0$ put $y_i=x_i/u_i$. Then $u^T y=0$ and
$x^TDx=(t^Ty)^2-\|y\|^2\le0$ with equality precisely for $x$ in the
span of $\alpha$. Hence $-D/2$ restricted to $e^\perp$ is a positive
semidefinite Gram form of rank two. Taking the images of $e_i-e_4$ in its
Euclidean quotient gives the sites, with the stated distances and dependence.
The resulting stress Laplacian is a negative multiple of $\alpha\alpha^T$,
so all forces vanish. The Gram form also gives uniqueness. The signs of the
affine dependence give the Radon partition. Three positive $t_i$ put the
negative one inside their triangle. Two of each give the intersecting diagonals
of a convex quadrilateral. One positive is impossible since $t_i<1$.
Examples are $(1,1,1,-1) /2$ and $(5,3,-1,-1)/6$ respectively.

## The four-dimensional shape Hessian

Use the normalizations $r_{ij}^2=1/(u_i u_j)$ and $q_i=t_i/\sqrt{u_i}$.
Changing length and charge scales multiplies the Hessian by a positive scalar.
For planar velocities $v_i$ put
$l_{ij}=(p_i-p_j)\cdot(v_i-v_j)/r_{ij}^2$, $V=\sum_i\alpha_i v_i$.
Let $S$ be the diagonal bilinear form on the six edges with entries $t_i t_j$.
Use $\mathbf 1$ for the constant edge vector. Direct differentiation gives

```math
H[v,v]=3 S(l,l)+\|V\|^2,\qquad S(l,\mathbf 1)=0 .
```

Indeed $w_{ij}=\alpha_i\alpha_j$ and the first variation vanishes.
The map $v\mapsto l$ has kernel the rigid motions. Fix a spanning triangle
by subtracting a translation and a rotation, then two independent directions
fix the fourth velocity. Hence its image is the entire five-dimensional
hyperplane displayed above. Dilation gives $\mathbf 1$, which is isotropic
since $\sum t_i=\sum t_i^2=1$. Pass to
$W=\mathbf 1^{\perp_S}/\langle\mathbf 1\rangle$. This removes one positive
and one negative square from $S$ (pair the isotropic vector with a dual one).

Set $E=\{e,t\}^\perp$ in Euclidean four-space, $h_i=\sum_{j\ne i}t_j l_{ij}$,
and $A l=\mathrm{proj}_E h$. Adding a constant to $l$ adds a multiple of $u$
to $h$, so $A$ is defined on $W$. We claim $\|V\|^2=2\|A l\|^2$.
In fact $y=\dot D\alpha=2(h_i/u_i)_i$ also equals $c e-2PV$ for a scalar $c$
by differentiating the distances while holding $\alpha$ fixed.
Choose $b$ with $e^Tb=0$, $P^Tb=V$. Then $Db=y$ up to a constant vector.
Since $e^TD^{-1}e=0$, we get
$y^TD^{-1}y=b^TDb=-2\|V\|^2$. The explicit inverse gives instead
$-4(\|h\|^2-(\sum h_i)^2/3)$. As $h\perp t$ and $u=e-t$ has squared length
three and is perpendicular to $t$, this proves the claim.

The $S$-dual of $l\mapsto z^T A l$ for $z\in E$ is the edge vector with
entries $z_i/t_i+z_j/t_j$. It belongs to the hyperplane since $z\perp u$.
Its $S$-square is $\sum_i(1/t_i-2)z_i^2$, using $e^Tz=0$. Consequently

```math
K=I_E+\tfrac23 A S^{-1} A^T
=\tfrac13\,\mathrm{diag}((2-t_i)/t_i)\big|_E
```

as forms, with $S$ now on $W$. Write $R$ for the unrestricted diagonal
matrix on the right before division by three. In the basis $e,t$ the
restriction of $R^{-1}$ has matrix

```math
\begin{pmatrix} B & 2B-1 \\ 2B-1 & 4B-3\end{pmatrix},
\qquad B=\sum_i\frac{t_i}{2-t_i},\qquad
1-B=\frac12\sum_i\frac{t_i^2(1-t_i)}{2-t_i}>0 .
```

The determinant is $B-1<0$. The identity follows by subtracting
$\sum t_i(1-t_i)/2=0$. Thus the $R$-orthogonal complement of $E$, spanned by
$R^{-1}e,R^{-1}t$, takes one square of each sign. If $m$ entries of $t$ are
negative, $K$ has $m-1$ negative squares and no kernel.

Before removing the isotropic pair the edge form has $m(4-m)$ negative squares.
Finally eliminate either diagonal block of
$\left(\begin{smallmatrix}3S&\sqrt2 A^T\\ \sqrt2 A&-I_E\end{smallmatrix}\right)$.
This gives the same inertia for $H|_W\oplus(-I_E)$ and $3S\oplus(-K)$.
Thus the negative count of $H|_W$ is $m(4-m)-1-(m-1)=2$ for both $m=1,2$,
with no zero. In space the normal velocities decouple and contribute
$(\sum\alpha_i v_{i,\perp})^2$, one positive square and three zeros. This
proves the full inertia statement.

## Corollaries and scope

For the planar problem with fixed labels, when the test passes there are
exactly two classes if only translations, positive dilations and rotations
are allowed. A reflection exchanges them. An orientation-reversing map
cannot fix a labelled spanning triangle pointwise. In space the reflection
can be implemented by a rotation of the plane about a line in it.

The same argument works for $N=d+2$ charges spanning $\mathbb R^d$, $d\ge2$,
with the $1/r$ potential. Keep the two moment equations on $t$, replace
$\sum u_i=3$ and $\|u\|^2=3$ by $N-1$ in the distance calculation and projection,
and take $E$ of dimension $N-2$. The factor three from differentiating the
potential is unchanged. The complete framework still has only rigid motions
in the kernel of the length differential. In a spanning simplex basis the
differential preserves all inner products to first order, hence is
skew-symmetric after translation, and the last velocity is determined.
The rank is $dN-d(d+1)/2=\binom N2-1$. The same two-by-two determinant
therefore gives shape index $m(N-m-1)$ with no further kernel.
This extension concerns full affine span in that dimension.

Dividing each equilibrium equation by $q_i$ gives the signed-mass equations
with multiplier zero. [Yu and Zhu](https://journals.sns.it/index.php/annaliscienze/article/download/7364/2935)
treat nonzero multipliers by normalisation to $\pm1$.
[Piña and Lonngi](https://arxiv.org/abs/1212.3219) use related signed
Dziobek equations. [Hu and Zhou](https://arxiv.org/abs/2609.12817)
study effective interactions $m_i m_j-e_i e_j$ with positive masses.
The factorisation here uses pure pair products and does not extend the
test to their general mixed interaction.

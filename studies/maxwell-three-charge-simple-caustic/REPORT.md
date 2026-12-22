# Why three cusps survive every triangle, and what changes in space

## Summary

For three positive Coulomb charges at noncollinear sites the open minimum set in the physical triangle is a **strictly convex disk**. Its boundary is regular analytic. Its projective charge image is an embedded curve with **exactly three ordinary cusps**. Its tangent line turns strictly through one half-turn, both in the sum-one charge plane and in log ratios. There are no inflections on regular arcs. The sharp maximum number of equilibria is four.

Two ingredients have different jobs. A winding difference of $-3$ counts signed contacts. A negative reduced fourth derivative makes each contact count in the same direction. A separate quadratic inequality prevents backtracking of the charge tangent. The proof below gives the signs before any sampling.

For a regular tetrahedron with strengths $(1,1,1,q)$ the total counts for $q<1$, $q=1$, $q>1$ are respectively **5, 1, 3**. At the transition the whole Hessian vanishes. For the three specified bipyramids in Section 8 the exact totals are **24, 24, 18**. These examples make clear why a moment diagram alone cannot count inverse images.

### Provenance and scope

An earlier [bound of six](https://arxiv.org/abs/2607.28785) is recorded for this problem. The four-point target has since been addressed by [Kintali](https://shivakintali.github.io/Shiva-Kintali-Maxwell3.pdf) using projective charges and support envelopes, and in greater exponent generality by [Moran and Cordella](https://arxiv.org/abs/2612.22234). No priority claim is made here. The five-charge disproof is by [Arathoon, Ball and Kvalheim (ABK)](https://arxiv.org/pdf/2607.27197). Their theorem gives at least 24 for sufficiently small heights. Section 8 gives independent checks at specified heights.

An earlier numerical exploration motivates the checks in Section 1. The three-charge report ([`POINT_CHARGES_N3_REPORT.md`](../audit-s21g-n3-maxwell-exact-bound/POINT_CHARGES_N3_REPORT.md)), [`NOTE.md`](../../NOTE.md) and the bipyramid certificate [`n5-abk-bipyramid.json`](../../certificates/n5-abk-bipyramid.json) in this repository supply the reference configurations. The affine phase argument, the contact degree and the inverted frame follow earlier unpublished work on positive Riesz charges and on the labelled cusps of the all-exponent triangle, and the equal-charge control, mirror reduction and subdivision strategy follow an earlier study of five equal charges with exactly 18 equilibria. None of those studies is reproduced here. Section 6 identifies the Lean source. The verifier runs independently of these inputs.

## 1. Recursive reduction and tests of the foundations

Work backwards from an excess count. A fifth nondegenerate equilibrium would require a second minimum. Two minima would require two preimages on a sheet of fixed Jacobian sign. A Jordan boundary of a single disk rules this out by degree. To justify the Jordan property one needs control of both tangent-line variation and cusp reversals. The local inputs for both reduce to the multiplication of functions on a three-point probability space.

| Test | Planar problem | Spatial problem |
|---|---|---|
| 1. What could be a software or sampling effect? | Raster connectivity, missed crossings and angle unwrapping depend on resolution. An exact integer flood fill below reproduces the split. | A near-zero determinant can have either sign. Evaluate the determinant directly on interval boxes and check the independent Gram formula. |
| 2. What survives a change of basis? | Double the ray angles for topology, then invert the rays in the null frame for derivatives. The mass change is essential. | Exchange the list of weighted directions for its trace-one covariance. The elementary symmetric polynomials give the spectrum. |
| 3. What happens on the dual side? | Differentiate the annihilator of the charge image. Check the projective chart and log chart separately. A cusp is a zero of speed, an inflection a failure of the line to turn. | Factor the characteristic pencil and invert the equilibrium constraint using barycentrics. A point in the spectral diagram forgets the sites and the number of preimages. |
| 4. What forces the result? | A square orthogonal frame gives a cubic-moment relation, a strict physical curvature estimate, negative reduced quartic and positive turning forms. The signed degree then gives exactly three. | Trace zero, positivity and a real cubic give the sharp diagram. The tetrahedral branch derivative and bipyramid interval covers provide the additional global information. |

**Audit of the sampling evidence.** An earlier numerical exploration reported 250 cusp and crossing trials, with the finer geometry checks on 100. It records one angular failure at 720 rays and none at 2160. The direct descent timed out. Its two C programs, one for cusps and one for the dual curve, start rays at an approximate maximizer, step by a fixed length, and detect cubic sign changes. A chord-crossing test in log coordinates only detects strict crossings of sampled segments. The tangent routine uses the projective normal, whereas `Z` in the polygon test is logarithmic. The two curvature tests need separate justification. An angular jump of more than a half right-around turn in the line coordinate can be unwrapped with the wrong sign when the nearest increment is chosen modulo $\pi$ with cutoff $\pi/2$.

For sites $(0,0),(100,0),(22,6)$, take positive integers $i+j+k=N$. Write $X=100j+22k$, $Y=6k$ and $a,b,c$ for the squared distances from $(X,Y)$ to the sites multiplied by $N$ before taking distances. The exact mask is
$$
9\cdot600^2\,ijk(ia+jb+kc)>2abc .
$$
The six neighbors in $(i,j)$ change one coordinate by one or exchange one unit. Component sizes are $[2,43]$ at $N=90$ and $[712]$ at $N=360$. A thin oblique slice of a convex body can skip all six neighbors. Section 3 proves that **every** reported disconnection of this continuous set was spurious. This example reproduces the mechanism without assuming access to the original random draws.

## 2. From charge balance to one regular disk

Write $v_i=p_i-x$, $R_i=|v_i|^2=r_i^2$, $\kappa=\sum q_i/r_i^3$ and $\mu_i=q_i/(\kappa r_i^3)$. Then
$$
\nabla V=\kappa\sum_i\mu_i v_i,\qquad H=\kappa(3S-I),\qquad
S=\sum_i\mu_i v_i v_i^t/R_i.
$$
Equilibrium forces $x=\sum\mu_i p_i$. For a triangle the weights are unique barycentrics, and conversely $\Phi(x)=[\mu_i r_i^3]$ is the entire equilibrium surface. The out-of-plane eigenvalue is $-\kappa$. In the plane $B=3S-I_2$ has trace 1.

Write $D$ for twice the area, $J=\sum\mu_i R_i=\sum_{i<j}\mu_i\mu_j|p_i-p_j|^2$, $P=\prod R_i$. The pair $(i,j)$ has squared cross product $D^2\mu_k^2$ for the remaining $k$. Expanding the determinant gives
$$
\det S=\frac{D^2\mu_1\mu_2\mu_3 J}{P},\qquad
F=\det B=9\det S-2=\frac{2P_{\min}}P,\qquad
2P_{\min}=9D^2\mu_1\mu_2\mu_3 J-2P .
$$
These equations use $\sum\mu_i=1$. Homogenizing the first term of $2P_{\min}$ to degree six requires a factor $\sum\mu_i$. Vertices introduced by clearing $P$ are excluded.

For log ratios $L_i=\log(q_i/q_3)$, differentiating force balance gives
$$
[\mu_1v_1,\mu_2v_2]\,dL=-B\,dx .
$$
The determinant of the left matrix is $\mu_1\mu_2\mu_3$ times the oriented site determinant. Thus in $(\mu_1,\mu_2)$ coordinates $\det DL=F/(\mu_1\mu_2\mu_3)$. The charge differential has kernel $\ker B$ at every critical point. Put $M=\{F>0\}$ in the open triangle.

**Why does this set exist?** For opposite lengths $a,b,c$ and perimeter $l$, the incenter has $\mu=(a,b,c)/l$, $J=abc/l$ and $R_1=bc(l-2a)/l$ cyclically. Heron's formula gives $4D^2=l(l-2a)(l-2b)(l-2c)$. Hence $\det S=1/4$, $S=I_2/2$ there. The eigenvalues of $S$ are nonnegative and sum to one, so this is maximal.

**Why only one disk?** Use complex $v_i$, $e_i=v_i/\bar v_i$ and $Z=\sum\mu_i e_i$. Then
$$
2S-I_2=\begin{pmatrix}\Re Z&\Im Z\\\Im Z&-\Re Z\end{pmatrix},
\qquad F=(1-9|Z|^2)/4.
$$
The directions $e_i$ are distinct in the interior. Interpolate $e_i=Z+bv_i+c\bar v_i$ by a real affine map. The constant term follows from barycentric averaging. For counterclockwise sites, writing brackets for oriented area determinants, subtraction of the three fractions gives
$$
[e_2-e_1,e_3-e_1]=-4[v_1,v_2][v_2,v_3][v_3,v_1]/P<0 .
$$
Thus $|b|^2-|c|^2<0$. With $W=\sum\mu_i/\bar v_i$, division by $v_i$ and $\bar v_i$ and averaging give $W=Z\bar W+b+c\bar Z$ and $\sum\mu_i e_i/\bar v_i=ZW+bZ+c$. Write $\partial_x$ here for the complex Wirtinger derivative. Differentiating barycentrics with the sample values frozen gives the affine slopes. Differentiating the directions gives the remaining terms,
$$
Z_x=b-W,\qquad Z_{\bar x}=2c+Z(W+b),\qquad
\partial_x|Z|^2=2Z\bar c+|Z|^2\bar b-c\bar Z^2 .
$$
The leading term dominates for $0<|Z|<1$. At a zero the differential is $2c\,d\bar x$, invertible and orientation reversing.

At an open edge the two surviving squared directions agree. At a vertex one weight tends to one. Thus $|Z|\to1$ at the boundary. All closed sublevels below one are compact inside. The zeros are isolated and finite, and small sublevels are disjoint disks about them. On any compact band of positive squared levels below one the real vector field $\nabla|Z|^2/|\nabla|Z|^2|^2$ transports levels at unit speed, so these disks can only acquire collars. Any two zeros can be joined by a compact path with maximum below one, forcing uniqueness. This proves the disk assertion, analytic regularity of $\partial M$ and winding $-1$ of $Z$ there with counterclockwise traversal.


## 3. One frame controls physical curvature, cusps and turning

### 3.1 Why three atoms matter

Work at a boundary point. Choose a positively oriented orthonormal frame with first axis the null line of $B$, so $S=\operatorname{diag}(1/3,2/3)$. Invert the displacements and change the weights,
$$
(h_i,k_i)=v_i/R_i,\qquad w_i=\mu_i R_i/J,\qquad
\mathbb E g=\sum_i w_i g_i.
$$
Then $\mathbb E(h,k)=0$ and the covariance is $\operatorname{diag}(\delta,2\delta)$ with $\delta=1/(3J)$. Rescale lengths by $\sqrt\delta$ at this point and keep these units fixed during differentiation. In these units $\delta=1$, $J=1/3$. Normalize charges to $\kappa=1$ at the point. Below $h,k$ are random variables on the three sites, unrelated to an apex height.

The functions $1,h,k/\sqrt2$ are a complete orthonormal basis. Put
$$
(a,b,c,d)=\mathbb E(h^3,h^2k,hk^2,k^3).
$$
Projection onto the three basis elements gives pointwise identities
$$
h^2=1+ah+bk/2,\quad hk=bh+ck/2,\quad k^2=2+ch+dk/2.
$$
Compute $\mathbb E h^2 k^2$ once as $\langle h^2,k^2\rangle$ and once as $\|hk\|^2$. The key constraint is
$$
\boxed{4+2ac+bd-2b^2-c^2=0.}\tag{1}
$$
Likewise the moments of $h^4,h^3k,h^2k^2,hk^3,k^4$ are
$$
1+a^2+b^2/2,\quad ab+bc/2,\quad b^2+c^2/2,\quad bc+cd/2,\quad 4+c^2+d^2/2.
$$
With more than three atoms the products can have residuals orthogonal to these functions. Trace one alone cannot justify (1).

### 3.2 Why the physical disk is strictly convex

Use a straight physical variation $(s,t)$ in this fixed frame. Set $R=h^2+k^2$ locally (the inverse squared distance), $m=hs+kt$, $L=3hs+3kt/2$, $\ell=L-\mathbb E(RL)/3$. Then $\mu_i'=\mu_i\ell_i$. Indeed these derivatives sum to zero and their displacement sum is $(s,t)$ by the second moments. Barycentrics are affine so their second derivatives vanish. In particular the charge logarithms have derivatives
$$
(\log q_i)'=\ell_i-3m_i=\text{common constant}-3k_i t/2 .
$$
Expand $B$ along this variation. Write
$$
A=2a-3c,\quad G=3b-d/2,\quad
N=(4b-d)s+(5c/2-a)t.
$$
The linear coefficients of $B_{11}$ and $B_{12}$ are respectively $As+Gt$ and $N$. For example they are the expectations of
$$
2h^2m-2shR+h^2\ell,\qquad 2hkm-R(sk+th)+hk\ell.
$$
Since $B=\operatorname{diag}(0,1)$ initially, $\nabla F=(A,G)$. Choose the tangent $(s,t)=(G,-A)$, with the inward normal on the left. The quadratic coefficient of $F$ in this direction is
$$
D_2=\mathbb E\big[h^2(4m^2-(s^2+t^2)R)-4shRm+s^2R^2+
(2h^2m-2shR)\ell\big]-N^2 .
$$
Indeed the moving squared distance divided by its initial value is $1-2m\tau+(s^2+t^2)R\tau^2$ at time $\tau$. Expanding its reciprocal proves the formula. The product of the two linear diagonal coefficients vanishes on this tangent.

Here is a dimensionless bound with no shape parameters. Put $T=t/\sqrt2$, $C=c/\sqrt2$, $r^2=s^2+T^2$. Substitute $a=(3c-t)/2$, $d=6b-2s$ into (1). Completing squares gives
$$
(b-s/4)^2+(C-T/4)^2=r^2/16-1 .
$$
Thus $|(b,C)|<r/2$. Using the fourth moments above, adding $(s^2-t^2/4)$ times (1) to $-D_2$ gives exactly
$$
-D_2=2r^4+(b^2-C^2)(T^2-s^2)+4bCsT+(bs-CT)(2s^2+T^2).
$$
The middle two terms together have magnitude at most $(b^2+C^2)r^2$ by the doubled-angle norm identity. The last has magnitude at most $2r^3|(b,C)|$. Hence $-D_2>3r^4/4$. This is a strict inward curvature test since $F>0$ inside and $\nabla F\ne0$. The counterclockwise oval has positive curvature everywhere. Its tangent makes one full turn by the turning theorem, so each linear functional has a unique maximum and minimum on it. Every point has a supporting line meeting it only there, proving strict convexity. In particular every interior point is a star center.

### 3.3 Why the signed count cannot cancel

The fixed-charge derivatives $V_{111}$ and $V_{112}$ at the point are $A$ and $4b-d$. The reduced quartic is
$$
Q_4=V_{1111}-3V_{112}^2/V_{22}
=\tfrac13\mathbb E(105h^4-90h^2R+9R^2)-3(4b-d)^2.
$$
Tangency of the kernel and the oval is $A=0$. At that point $a=3c/2$, and subtracting 24 times (1) from the expanded quartic yields
$$
\boxed{Q_4=-76-20b^2-39c^2-3d^2/2<0.}\tag{2}
$$
For original lengths the quartic divided by $\kappa$ is $\delta$ times this expression. Dilating the triangle by a factor $l$ multiplies that normalized value by $l^{-2}$. The value $-110.29$ observed in the earlier sampling is a sample statistic.

For clarity about fixed versus moving charges, in a fixed local physical frame use the Schur complement $f=H_{11}-H_{12}^2/H_{22}$ and $K=(1,-H_{12}/H_{22})$ for the actual Hessian with a smooth choice of projective representatives. On the equilibrium surface $f$ defines the same positive side as $F$. On the oval $D\Phi\,K=0$. Hence the moving derivative $L_0=df(K)$ there equals the fixed-charge derivative $D^3 V[K,K,K]$. A scale derivative multiplies a zero. At a tangency choose $K$ equal to the oriented tangent at the point. Differentiating this last identity **along the oval** there kills the first projective charge variation again. The derivative of the second component of $K$ is $-V_{112}/V_{22}$. The three slots give exactly (2) as the derivative of $L_0$. This argument avoids dropping any second variation of charges in a moving second derivative.

On a counterclockwise traversal the tangent line has degree $+2$ in $\mathbb{RP}^1$ (one unit per half-turn). The doubled null angle is $\arg Z+\pi$, hence has degree $-1$. The line of the kernel relative to the tangent has degree $-3$. At coincidence $L_0$ has the sign of the sine of the angle from oriented tangent to $K$ since $\nabla f$ points left. Formula (2) makes every crossing transverse with local degree $-1$. Compactness and the degree give **exactly three**.

In rank-one source and target coordinates write the map as $(x,y)\mapsto(x,w(x,y))$. The critical curve is $w_y=0$. At contact $w_{yy}=0$, regularity gives $w_{xy}\ne0$, and simple contact gives $w_{yyy}\ne0$ by differentiating $w_{yy}$ on the curve along the kernel. These tests are invariant under changing a defining function or null field by a nonzero smooth factor at a zero. The critical graph $x=x(y)$ has $x'=0$, $x''=-w_{yyy}/w_{xy}\ne0$. Its image $\gamma$ satisfies $\det(\gamma'',\gamma''')=2(x'')^2 w_{xy}\ne0$. This proves ordinary cusp type. The remaining points are folds.

### 3.4 Why the caustic has no inflections

Write $u$ for the smoothly varying unit null vector on a short arc. A projective conormal is $n_i=u\cdot v_i/r_i^3$. Equilibrium gives $n\cdot q=0$, and differentiating force balance gives $n\cdot q'=0$ on the oval. In the sum-one chart the normal is $(n_1-n_3,n_2-n_3)$, up to sign. This agrees with the earlier numerical computation up to conventions. The restricted conormal cannot vanish, by the rank of the force columns.

On the chosen physical tangent $(s,t)$, the transverse component of $u'$ is $-N$ by the simple eigenvalue equation. Use the test vector $p_i=q_i k_i$ in homogeneous charge space. Both $q,p$ are annihilated by $n$, and they are independent since $k$ has positive variance. A direct differentiation gives
$$
\frac32 n'\cdot p=-N+\frac12\mathbb E(-sRk+3hkm)=-Gs-(c-a)t .
$$
Since $n'\cdot q=0$, one can subtract any multiple of $q$ from $p$ to put it in the affine tangent plane. Thus a stationary normal line would force the displayed scalar to vanish, also at a cusp. For the log chart the normal has components $q_i n_i$, summing to zero. Test its derivative on $k$ modulo constants. The additional term after multiplication by $3/2$ is $-3ct/4$ by the formula for $(\log q_i)'$ above.

Use $j=0$ for the projective test and $j=1$ for log ratios. Substituting $(s,t)=(G,-A)$, the test is $-I_j/4$ with
$$
I_j=4[G^2-A((1+3j/4)c-a)] .
$$
Adding four times (1) gives
$$
\boxed{ I_j=16+28b^2-8bd+d^2+8a^2-(12+6j)ac+(8+9j)c^2\ \ge16. }\tag{3}
$$
The two blocks are positive definite by their principal minors. The tangent line therefore turns strictly. Its degree equals that of the null field. Indeed the conormal is obtained from the physical null vector by an invertible linear transformation that extends over the disk (use the two force columns, or their sum-one differences). Its determinant is positive for counterclockwise sites. Contract that matrix field to its value at an interior point. Taking the perpendicular preserves line degree. Thus the total unsigned line turning is $\pi$ in either chart.

**Actual polynomial test.** For either column $U$ of $\operatorname{adj}(PB)$ put $W$ equal to its positive quarter-turn. Compute
$$
m_{ij}= \sum_\nu \mu_\nu (v_\nu\cdot U)^i(v_\nu\cdot W)^j
              \prod_{\ell\ne\nu}R_\ell^2,\qquad i+j=3 .
$$
In the original expression for $I_j$ before adding (1), substitute $(m_{30},m_{21},m_{12},m_{03})$ for $(a,b,c,d)$ and sum the results over both columns. This is a polynomial after the constant barycentric denominators are cleared. Each nonzero column contributes $(P^2 J |U|^3\delta^{3/2})^2 I_j$ by homogeneity. A zero column contributes zero, and rank one guarantees some nonzero column. Thus this polynomial has **zero real zeros on the physical oval**, including its axis points. Using just the vanishing column would give false roots. The raw parametrized curvature numerator $\det(\gamma',\gamma'')$ does vanish at a cusp because speed vanishes there.


## 4. The simple-caustic lemma and the count

**Lemma.** Let a parametrized closed plane curve be regular on three open arcs, with continuous limiting tangent lines at the three joins and opposite one-sided oriented unit tangents at each join. Assume the line angle lifts strictly monotonically on each arc and the sum of its three absolute variations is $\pi$. The curve is one-to-one on the parameter circle. Ordinary cusps satisfy the join condition. Piecewise $C^2$ with ordinary cusp expansions at the joins suffices. The unsigned variation here excludes the three velocity reversals. Including a jump of $\pi$ at each reversal would already cost $3\pi$.

**Proof.** The line lifts continuously over a circuit, with endpoint change an integer multiple of $\pi$. Following oriented tangents adds a reversal at each join. Because the initial oriented tangent must return to itself, the line lift changes by an odd multiple of $\pi$. The variation budget forces equality in the triangle inequality. All three arcs turn the same way. Reverse traversal if necessary to take the lift increasing. Every proper subarc leaving a nonempty open complement has angle span strictly less than $\pi$.

Pick any two distinct parameters. Of the two connecting subarcs, one contains at most one join in its **interior**, even when an endpoint is a cusp. If it contains none, a unit vector bisecting its oriented tangent range has strictly positive scalar product with every interior velocity. The displacement cannot vanish. If it contains one, use the incoming oriented tangent at that cusp as horizontal axis. Before the cusp the directed angle relative to this axis lies in $(-\pi,0)$. After it the line angle lies in $(0,\pi)$ and the directed tangent has reversed. Both vertical velocities are strictly negative. The endpoints have different vertical coordinates. This excludes all coincidences, including tangential contacts and loops. Compactness and the Jordan curve theorem finish the assertion.

In fact the hull is the triangle of the cusps. For any arc its chord angle lies strictly between the two oriented tangent angles since its span is less than $\pi$. Projection onto the left chord normal decreases then increases along that arc, with equal endpoint values. On the next arc it decreases by the reversal, and on the third it increases back, since the unreversed angle stays between the chord angle and that angle plus $\pi$. Thus the chord supports the entire curve with the third cusp strictly to its right. Apply this to all three chords. The boundary is a curvilinear triangle, with no claim of a particular hypocycloid equation. The proof uses no extra convexity assumption on the enclosed region.

**Consequence for Maxwell.** The charge map on $M$ is a local diffeomorphism of constant orientation. At a target off the Jordan curve its degree equals the winding number of the boundary, of absolute value at most one. Every preimage contributes the same sign. Exterior targets have none, interior targets one. A boundary target cannot have an interior preimage, since its open image would meet the exterior. This proves injectivity on the closed disk.

On a large planar circle the gradient winds once. Each small positively oriented circle about a site has winding one. Subtracting these three gives the total equilibrium index $-2$. There are no maxima by positive trace. Thus in the Morse case the count is $2+2m$ for $m$ minima. On the curve there is just one degenerate equilibrium. A fold has local gradient index zero, a cusp index $-1$. Indeed eliminate the positive transverse derivative by the implicit function theorem, using the transverse gradient as a local coordinate. The remaining scalar gradient has a leading nonzero quadratic at a fold and a cubic of coefficient $Q_4/6<0$ at a cusp. The transverse degree is positive. All equilibria are isolated and stay away from the poles and infinity by dominance and confinement. This gives the full classification.

| Target | Regular minima | Regular saddles | Degenerate | Total |
|---|---:|---:|---:|---:|
| Exterior | 0 | 2 | 0 | 2 |
| Regular caustic arc | 0 | 2 | 1 | 3 |
| Cusp | 0 | 1 | 1 | 2 |
| Interior | 1 | 3 | 0 | 4 |

For distinct collinear positive sites the gradient confines equilibria to the line. Between consecutive poles the second derivative is strictly positive and the first derivative ranges from negative to positive infinity. There are two equilibria for three sites.

## 5. Isosceles family, exact boxes and the limits

Take $(-1,0),(1,0),(0,h)$ with $h>0$. Barycentrics are $((1-y/h-x)/2,(1-y/h+x)/2,y/h)$. For unit base strengths the axis requires
$$
q(y)=\frac{2y(h-y)^2}{(1+y^2)^{3/2}},\quad
q'(y)=\frac{2(h-y)(h-3y-2hy^2)}{(1+y^2)^{5/2}} .
$$
There $B_{11}=3(1-y/h)/(1+y^2)-1$ and $B_{22}=1-B_{11}$. The lower fold and upper pitchfork are
$$
y_*=\frac{2h}{3+\sqrt{9+8h^2}},\qquad y_{\rm pitch}=2y_*.
$$
The upper null direction is horizontal and tangent, the lower is vertical and transverse. The interval between is in $M$. Reflection pairs the remaining cusps. The formula holds for every height, including $\sqrt3$.

### Radical-free chart used for computation

Use $(x,y)=(hu,hv)$, $l=h^2$ in the flat chart and $(x,y)=(u,v)$, $l=1/h$ in the tall chart. Set $z=u^2$. Define the following auxiliary quantities locally.
$$
(p,r)=(l,1)\ \text{or}\ (1,l),\quad m=1-rv,\quad s=pz,\quad
R=1+s+pv^2,\quad W=R^2-4s,\quad L=m^2+r^2z,\quad D=WL .
$$
The interior tests are $v>0,m>0,m^2>s$. Use $J_0=m(1+lv)-s$ in the flat chart and $J_0=m(l+v)-ls$ in the tall chart. Adding the three rank-one projectors gives
$$
B_0=pv^2(mR+2s)L+(1-m)m^2W,\qquad
C_0=pv[m(R-2)-R+2s]L-(1-m)mrW,
$$
$$
S_{22}=B_0/D,\qquad S_{12}=uC_0/D,\qquad
E=9(m^2-s)vJ_0-2D=DF .
$$
In particular $9(B_0(D-B_0)-zC_0^2)=D(E+2D)$. For nonaxial contacts solve
$$
E=0,\qquad G_0=(2D-3B_0)E_v-6z C_0 E_z=0 .
$$
This is the second row of the adjugate applied to the physical gradient, since the coordinate scaling is isotropic and $E_u=2uE_z$. Here $C_0<0$ for finite positive height because $m(R-2)-R+2s=-(1-m)R-2m+2s<0$. The selected row is nonzero. No squaring of signed radicals is required. The axis uses $X(v)=2-3rv-pv^2$ with pitch at its positive root and fold at half this value.

### What the verifier certifies

The grid contains $i/128$ and $128/i$ for $1\le i\le128$ with duplication removed, plus $10^{\pm8},10^{\pm24}$. This is **259 distinct rational heights**. The equilateral check uses $l=3$ exactly in the flat chart. It also runs intermediate continuation values. Each ordinary grid calculation isolates the positive off-axis solution in $(z,v)$ to coordinate radius $10^{-14}$ and takes a verified positive square root of $z$. Reflection and the pitch enclosure give three disjoint contact boxes. The count proof excludes further contacts. The strict curvature and turning proofs cover all heights between grid points as well.

For clarity the interval test used here and in Section 8 is the following. For a square box $B$ of radius $\rho$ about $c$ use an exact inverse $Y$ of the midpoint interval Jacobian matrix. If, row by row,
$$
|(Y f(c))_i|+\rho\sum_j |(I-Y Df(B))_{ij}|<\rho/2
$$
with interval upper magnitudes, $x\mapsto x-Yf(x)$ is a contraction into $B$. This proves existence and uniqueness for every fixed parameter in the input interval. Newton iterates only propose centers. Polynomial evaluations use common integer denominators and monotone monomials on nonnegative boxes. Square roots are bounded by integer square roots with endpoints checked by squaring. The binary search or rounding of a proposed center carries no proof weight.

For (3) the interval check normalizes each two-variable block by the square of the larger absolute coordinate. By simultaneous sign symmetry the normalized pair is $(1,u)$ or $(u,1)$, $-1\le u\le1$. The script encloses each block on 256 rational subintervals in both orders, obtaining strict bounds $1/4$ and $44$ for every nonzero normalized block. Zero blocks contribute zero. This is an interval sign certificate on the **entire** boundary, independent of spatial meshing. The polynomial identities and the analytic reduction are essential to using this small cover.

### Flat and tall limits

The axis endpoints have $y_*/h\to1/3$, $y_{\rm pitch}/h\to2/3$ as $h\downarrow0$ and $y_*\to1/\sqrt2$, $y_{\rm pitch}\to\sqrt2$ as $h\to\infty$. Setting $l=0$ in the two cleared equations gives the following limits.

| Chart | Limiting $E$ | Limiting $(z,v)$ at a reflected pair |
|---|---|---|
| Flat | $(1-v)^2(9v(1-v)-2)-2z$ | $(49/1536,5/12)$ |
| Tall | $-2z^2-13zv^2+4z-2v^4+5v^2-2$ | $(13/153,\sqrt{98/153})$ |

Substitution verifies $E=G_0=0$ there. In both charts the contraction test runs **uniformly for $0\le l\le10^{-13}$** with coordinate radius $10^{-8}$ in $(z,v)$. Outward enclosures in chart coordinates follow.

| Range | Pitch ordinate | Off-axis $\lvert u\rvert$ | Off-axis $v$ |
|---|---|---|---|
| Flat tail | $[666666,666667]/10^6$ | $[178608,178609]/10^6$ | $[416666,416667]/10^6$ |
| Equilateral in flat chart | $[45742710,45742711]/10^8$ | $[10746836,10746837]/10^8$ | $[27128644,27128645]/10^8$ |
| Tall tail | $[1414213,1414214]/10^6$ | $[291491,291492]/10^6$ | $[800326,800327]/10^6$ |

A degenerating coordinate chart may create extra algebraic solutions at a removed site. The uniform contact boxes account for all three actual cusps for every positive finite height in the tails, and (3) excludes any missing inflection there. The collinear limiting charges themselves are a different problem.


## 6. The exact three-dimensional moment diagram

**What was checked in Lean source?** The relevant module is [CaelisContinuumInversion.lean](https://github.com/Foundation-0/continuum/blob/0a660aac0707e7ff9b3ae9bef9e82e2b8be41161/studies/caelis-continuum-inversion-v1/lean/CaelisContinuumInversion.lean) at the inspected `origin/main` revision. Its companion `VerifyAxioms.lean` contains 206 `#print axioms` commands. The integer theorems `global_gramDet2_newton_girard_eq` and `global_cayleyMenger_newton_girard_eq` use ordered tuples, hence factors two and six. The dimension-three reductions include `newtonE2_3x3_eq_two_elemSym2` and `newtonE3_3x3_eq_six_det3`. The theorem `det3_char_poly_exact` expands the pencil and `thomson_schur_resolvent_generating_fn_3x3` proves the polynomial adjugate identity. This was source inspection. The author did not rebuild Lean or independently audit the reported empty axiom lists. The Coulomb normalization, differential geometry and isolation claims are separate from these integer identities.

Let $u_i=v_i/r_i$ now be three-dimensional. Apply Cauchy-Binet to the matrix with columns $\sqrt{\mu_i}u_i$, summing over principal minors. Equivalently use the second moment $S$ and the recurrence $B_0=I$, $B_j=e_j I-S B_{j-1}$, $j e_j=\operatorname{tr}(SB_{j-1})$. Put $E=e_2$, $F=e_3$ in the remainder of the report. With $w_i=\mu_i/R_i$ the square roots disappear,
$$
\begin{aligned}
E&=\sum_{i<j}\mu_i\mu_j|u_i\times u_j|^2
=\sum_{i<j}w_iw_j(R_iR_j-(v_i\cdot v_j)^2)
=\frac{1-\operatorname{tr}(S^2)}2,\\
F&=\sum_{i<j<k}\mu_i\mu_j\mu_k\det(u_i,u_j,u_k)^2
=\sum_{i<j<k}w_iw_jw_k\det(v_i,v_j,v_k)^2
=\frac{1-3\operatorname{tr}(S^2)+2\operatorname{tr}(S^3)}6 .
\end{aligned}
$$
These are rational functions of the displacements and equilibrium weights. Specifying rational physical charges alone need not make the weights rational. Ordered repeats have zero Gram determinant. This explains the precise passage from the cleared Lean identities to the real formulas, also directly polynomial by Cauchy-Binet.

For $K=3S-I_3$ the pencil $\det(I+tS)=1+t+t^2 E+t^3 F$ gives
$$
D=\det K=27F-9E+2,\qquad
\det(\lambda I-K)=\lambda^3+(9E-3)\lambda-D .
$$
The physical determinant is $\kappa^3D$. The discriminant in the usual squared eigenvalue difference convention is
$$
\operatorname{disc}K=108(1-3E)^3-27D^2
=729(E^2-4E^3-4F+18EF-27F^2).
$$
For the physical Hessian multiply this by $\kappa^6$. Repeated eigenvalues and singular matrices have different tests.

**Why the Morse change?** Each unit projector has trace one, so $\operatorname{tr}K=0$, the pointwise harmonicity of $1/r$ off its pole. The strong maximum principle excludes even degenerate extrema since the potential is nonconstant. A nonsingular Hessian has index 1 for $D<0$ and 2 for $D>0$, counting negative eigenvalues. On the singular locus the spectrum is either $(0,t,-t)$ or all zero. At a coplanar equilibrium the normal eigenvalue of $K$ is $-1$, leaving trace $+1$ in the plane and $D=2-9E$. This is the exact sign change linking the two tests. For $n$ positive poles in space, the outward electric field has degree one at infinity and around each pole. Since its Jacobian is $-H$, the Morse balance is $m_2-m_1=n-1$.

### Sharp feasible set and degeneracy segment

Write $r=\sqrt{1-3E}$. For $0\le E\le 1/3$ the complete range is
$$
\boxed{
\max\left(0,\frac{1-3r^2-2r^3}{27}\right)
\le F\le \frac{1-3r^2+2r^3}{27}.
}
$$
Trace one and positivity give the horizontal range. The discriminant gives $|D|\le2r^3$ and positivity gives $F\ge0$. Conversely the inequalities ensure that $\lambda^3-\lambda^2+E\lambda-F$ has three real roots, including multiplicities. For negative $\lambda$ every term is nonpositive and the first is strictly negative. Thus these roots are feasible eigenvalues. On the double-root boundaries the spectrum is $((1\mp r)/3,(1\mp r)/3,(1\pm2r)/3)$ with signs paired. The lower curved boundary becomes feasible at $E=1/4$ and the lower boundary to its left is rank deficient. This is a curved spectral image, not a polytope.

Sharpness already holds with four free sites. For eigenvalues $\lambda_i>0$ take the four sign patterns of product $+1$ applied to $(\sqrt{\lambda_1},\sqrt{\lambda_2},\sqrt{\lambda_3})$, equal weights and unit radii about zero. Their mean vanishes and their second moment is diagonal. Rank two also works. At rank one use two distinct symmetric pairs along a line. Additional sites can split a weight along its ray using distinct positive radii with unchanged weighted mean radius and $q_i=\kappa\mu_i r_i^3$. A fixed noncoplanar configuration necessarily has full rank at equilibrium. The diagram describes all PSD moments without fixing the sites.

The degeneration locus consists exactly of
$$
F=(9E-2)/27,\qquad 2/9\le E\le1/3 .
$$
Indeed the eigenvalues of $S$ are $1/3,1/3+t,1/3-t$ for $0\le t\le1/3$, giving $E=1/3-t^2$, $F=1/27-t^2/3$. The segment goes from the planar threshold to the isotropic point. The discriminant only vanishes on this segment at the isotropic end.

## 7. Regular tetrahedron with one variable strength

Use unit equatorial circumradius, base plane $z=0$, apex altitude $H=\sqrt2$ and strengths $(1,1,1,q)$. The axis equilibrium at $z=Hw$ requires
$$
q=\frac{3z(H-z)^2}{(1+z^2)^{3/2}},\qquad
q^2=\frac{72w^2(1-w)^4}{(1+2w^2)^3},\quad 0<w<1 .
$$
There $S=\operatorname{diag}(s,s,1-2s)$ with $s=(1-w)/(2(1+2w^2))$, since the apex barycentric weight is $w$. Consequently
$$
(E,F)=(2s-3s^2,s^2(1-2s)),\qquad
D=-2(3s-1)^3,\qquad 3s-1=\frac{(1+w)(1-4w)}{2(1+2w^2)}.
$$
The axial derivative has sign $H-3z-2Hz^2$, or $(1+w)(1-4w)$. The unique maximum has $w=1/4$ and $q=1$. Both transverse eigenvalues and the axial eigenvalue vanish simultaneously at $(E,F)=(1/3,1/27)$. The two axial roots for $q<1$ have indices 1 at the smaller and 2 at the larger height. There are none for $q>1$. Thus the analogue of the two distinct planar thresholds is **one coincident threshold**. The axial restriction has a quadratic maximum, but the full Hessian has corank three.

### Why no second threshold off the axis?

Represent the regular simplex in $\mathbf1^\perp\subset\mathbb R^4$ by $p_i=e_i-\mathbf1/4$ (a common similarity). At barycentrics $\mu$ the squared radii are $R_i=1+\sum\mu_j^2-2\mu_i$. All base values $\mu_i(C-2\mu_i)^{3/2}$ coincide, with $C=1+\sum\mu_j^2$. For fixed $C$ this function increases up to $C/5$ and decreases afterwards on $(0,C/2)$. So off axis exactly two base weights coincide. Let the singleton, repeated base and apex weights be
$$
\mu=(x^3,1,1,y)/T,\qquad T=x^3+2+y,\qquad x,y>0,\quad x\ne1 .
$$
There are three choices of singleton. Equality of base charges gives $R_2=x^2R_1$, hence $R_2=2L/T$ with $L=x^2(x^2+x+1)/(x+1)$. Put $R=x^6+2x^3+3$, so $R_4=2R/T^2$. The remaining constraint and strength are
$$
P=(x+1)y^2+(1+x-x^2)y+1+x-2x^2-x^3-x^4-x^5=0,\quad
Q=q^2=y^2\left(\frac{R}{LT}\right)^3 .
$$
The constant term has one positive root $\alpha\in(0,1)$ by the sign rule and the endpoint values. For $0<x\le\alpha$ the linear coefficient is positive, giving no positive $y$. For $x>\alpha$ there is exactly one positive root and $P_y>0$. Extend through $x=1$ where $y=1$.

Let $K=x^2+x+1$. The derivative on that root satisfies
$$
xy(x+1)KTR\, P_y\,\frac{d\log Q}{dx}
=\frac{2(x-1)^2}{x+1} B(x)C(x,y),
$$
$$
\begin{aligned}
B(x)&=4x^9+20x^8+60x^7+119x^6+175x^5+210x^4+189x^3+114x^2+45x+9,\\
C(x,y)&=x^7+x^6+x^5+5x^4+5x^3+2x^2+3x+3\\
&\quad +(2x^4+2x^3+x^2+3x+3)y .
\end{aligned}
$$
To check, multiply the partial log derivatives by $P_y,-P_x$ respectively, add, clear denominators, then replace $(x+1)y^2$ using $P=0$. The verifier performs this polynomial reduction. Thus $Q$ is strictly increasing from zero to infinity ($y\sim x^2$ at infinity) with $Q(1)=1$ and $Q=1+14(x-1)^3+O((x-1)^4)$. Each of the three off-axis branches therefore passes through the same central point at the same strength.

**Nonsingularity check.** In the mirror the base equality is equivalent to $P=0$ up to smooth nonzero factors off $x=1$, since taking positive powers and dividing by $x^2-1$ are regular there. The second equation $Q=q^2$ may use the substituted $R_2$ on that curve. The two derivatives just proved give rank two. In the antisymmetric direction of the repeated pair the variation of $C=1+\sum\mu_j^2$ vanishes, and the derivative of their charge difference is nonzero since the repeated level cannot be the unique maximum of the base function while another level gives the same value. Symmetry splits off this third direction. The force columns for independent charge ratios span three dimensions, so the full physical Hessian is nonsingular there. The three symmetry mates have the same index, which must be 2 by the degree balance, since the two axial contributions cancel when present.

| Strength | Axial points | Off axis | Total | Indices |
|---|---:|---:|---:|---|
| $0<q<1$ | 2 | 3 | 5 | one 1, four 2 |
| $q=1$ | 1 | 0 | 1 | zero Hessian |
| $q>1$ | 0 | 3 | 3 | three 2 |

For the off-axis moment coordinates use these explicit rational functions with the displayed $\mu$ and $R_i$,
$$
E=\sum_{i<j}\mu_i\mu_j\left(1-\frac{(R_i+R_j-2)^2}{4R_iR_j}\right),
\qquad F=\frac{4(\prod_i\mu_i)\sum_i\mu_iR_i}{\prod_i R_i}.
$$
The side squared is two, and the squared parallelotope volume from three edges is four. Omitting vertex $i$ multiplies this squared volume by $\mu_i^2$ for the three displacements, proving the formula. This parametrizes the off-axis signature without recovering radicals. The three symmetry mates have identical $(E,F)$. At $q=1$ the sole equilibrium has local gradient degree $+3$ by the outer and pole degrees in Section 6. This accounts for the signed sum on either side of the transition. It also shows why following the determinant alone cannot recover the number of points that coalesce.

## 8. Five charges in $\mathbb R^3$

Place unit charges at $(1,0,0)$ and $(-1/2,\pm\sqrt3/2,0)$, and charges of strength $q$ at $(0,0,\pm h)$. The table gives exact counts of distinct equilibria. The last column counts leaves of the interval cover in the order explained below.

| Case | $h$ | $q$ per pole | $(m_1,m_2)$ | Total | Leaves by test |
|---|---|---|---|---:|---|
| ABK | $1/\sqrt{32}$ | $(3/4-5h^2/32)h^3$ | $(10,14)$ | 24 | 18, 2, 128, 2309 |
| Rational strength | $1/\sqrt{32}$ | $541/131072$ | $(10,14)$ | 24 | 11, 2, 130, 1500 |
| Equal strengths | $28/25$ | $1$ | $(7,11)$ | 18 | 7, 2, 80, 907 |

All three exceed $(5-1)^2=16$. Each has $m_2-m_1=4$. An extra pair of opposite indices leaves that difference unchanged, so completeness needs a separate proof.

### The centre and axis

Write $t=q/h^3$, $W=3+2t$. At the origin
$$
S=\frac{1}{W}\operatorname{diag}(3/2,3/2,2t),\quad
E=\frac{9/4+6t}{W^2},\quad F=\frac{9t}{2W^3},\quad
D=-2\left(\frac{3/2-2t}{W}\right)^3.
$$
Thus $t=3/4$ gives the isotropic endpoint of the singular segment. Each test has $t<3/4$. On $0<z<h$ the axial electric field divided by $z$ is
$$
3(1+z^2)^{-3/2}-4qh/(h^2-z^2)^2.
$$
It decreases strictly from $3-4t$ to $-\infty$. Hence there is exactly one reflected pair besides the origin. This scalar test leaves the off-axis count undetermined.

### Why a two-dimensional cover suffices

Let $u$ be the horizontal position, $a_i$ the three horizontal unit vertices, $t_i=u\cdot a_i$, and $w_i=(1+\lVert u\rVert^2+z^2-2t_i)^{-3/2}$. Horizontal balance gives $\kappa u=\sum_{i=1}^3 w_i a_i$. Since distinct vertices have dot product $-1/2$,
$$
2\kappa t_i=3w_i-\sum_{j=1}^3 w_j.
$$
The samples $(t_i,w_i)$ lie on a line. The function of $t_i$ defining $w_i$ has strictly positive second derivative throughout their span. Three distinct arguments are impossible. Two projections coincide, placing the point in a vertical reflection plane. Rotation, reflection in the equator and convex hull confinement reduce the search to $y=0$, $-1/2\le x\le1$, $0\le z\le h$. The omitted gradient component vanishes identically there. Both signs of $x$ matter.

For each representative, `atlas` applies the Section 5 contraction test to $(V_x,V_z)$ on a square of radius $10^{-16}$ and `cover` repeats it at $10^{-8}$. For centres with $x=0$, symmetry makes the midpoint Jacobian diagonal and the contraction preserves the axis. Its fixed point therefore lies on the axis. Equatorial boxes are fixed by reflection and uniqueness. All other coordinates marked nonzero are separated from zero. Distinct representatives have disjoint small boxes. Each nonaxial orbit meets this signed mirror in just one horizontal position, so the multiplicity is three for $x\ne0$ and one otherwise, doubled for $z>0$.

The verifier bisects the longer side using outward rounding on a grid of step $2^{-78}$. It accepts a leaf in the first applicable case.

1. The leaf lies inside a larger uniqueness square already certified.
2. The leaf lies within $1/128$ of a pole. All separations exceed $1/3$ and all strengths lie in $(1/256,1]$. Away from the pole itself its field dominates because $128^2/256>4/(1/3-1/128)^2$.
3. Direct interval evaluation excludes zero from a gradient component.
4. The mean value enclosure $f(c)+Df(B)(B-c)$ excludes zero from a component, with $f=(V_x,V_z)$ and $c$ the grid midpoint of the leaf $B$.

Every leaf passed. The small boxes also enclose the **full** three-dimensional $S$, including the transverse entry from the two vertices with $y^2=3/4$. The direct determinant interval excludes zero and overlaps the independent expression $27F-9E+2$ in each box. This proves isolation in space and fixes the Morse index.

### Orbit signatures

Each integer $k$ in the last three columns stands for the closed interval $[k,k+1]/10^{12}$. Rows follow the verifier's seed order. The two determinants closest to zero at the rational strength have opposite signs despite nearly identical moments. Rounding the moments before evaluating $D$ could lose this distinction.

| Case | Orbit size | Index | $E$ | $F$ | $D$ |
|---|---:|---:|---:|---:|---:|
| ABK | 1 | 1 | 333331756663 | 37036510718 | -20575 |
| ABK | 2 | 2 | 333327046835 | 37034947604 | 163804 |
| ABK | 3 | 2 | 249848616032 | 11166291946 | 52852338266 |
| ABK | 3 | 1 | 301150209462 | 25876462899 | -11687386867 |
| ABK | 3 | 2 | 333329451158 | 37035745371 | 64618 |
| ABK | 6 | 1 | 333289121233 | 37022282366 | -467199 |
| ABK | 6 | 2 | 333193551543 | 36990522156 | 2134348 |
| rational | 1 | 1 | 333332800077 | 37036859135 | -4047 |
| rational | 2 | 2 | 333331204285 | 37036328550 | 32284 |
| rational | 3 | 2 | 250632790818 | 11338496796 | 50444296147 |
| rational | 3 | 1 | 300152236290 | 25534939486 | -11926760477 |
| rational | 3 | 2 | 333332050074 | 37036609745 | 12467 |
| rational | 6 | 1 | 333325632986 | 37034466282 | -107245 |
| rational | 6 | 2 | 333070163400 | 36949773022 | 12401008 |
| equal | 1 | 1 | 333233799546 | 37003476896 | -10319715 |
| equal | 2 | 2 | 332942788526 | 36909826104 | 80208090 |
| equal | 3 | 2 | 333096775801 | 36959349437 | 31452589 |
| equal | 6 | 1 | 332113006013 | 36620864013 | -253725749 |
| equal | 6 | 2 | 299156866504 | 26591209327 | 25550853301 |

## 9. What remains open

**Four sites.** For an affinely independent tetrahedron, barycentric coordinates determine a unique projective charge vector at every interior point. The diagram detects the singularities of this map. It loses the multiplicity of its regular values. Even in Section 7 three distinct preimages have the same spectrum. The proof there uses equal base strengths and regular edge lengths to reduce the problem to one monotone branch. Neither reduction holds for an arbitrary tetrahedron.

**Hypothesis to test.** For any such tetrahedron, every regular positive charge value has at most three index-1 preimages. Since $m_2-m_1=3$, this would give at most nine equilibria for regular values. Four disjoint certified roots with $D<0$ at one regular value would refute it. One route is to subdivide the barycentric region $D<0$ and bound how many of its pieces can map to a common charge. A proof for regular values would still need a separate argument for singular fibres.

**Five sites.** For five sites spanning space, the equations $\sum\mu_i=1$ and $\sum\mu_i p_i=x$ leave one free weight before imposing the charge ratios. The mirror argument removes this difficulty only under symmetry. The three covers establish fixed-parameter counts. They give neither a maximum over bipyramids nor a bound for arbitrary sites.

**Hypothesis to test.** At $h=1/\sqrt{32}$ the seven orbits stay nonsingular and exhaust the equilibria throughout the closed interval between the ABK and rational strengths. The endpoint counts alone allow intervening births and deaths. Subdivide the mirror together with $q$ and exclude simultaneous zeros of $(V_x,V_z,D)$. Compact confinement and uniform pole dominance then keep the count constant by the implicit function theorem. A certified singular equilibrium anywhere on the segment refutes the hypothesis, even if the counts on its two sides agree.

**Related work.** This folder pairs the simple-caustic proof and tetrahedral classification with the exact replay and the five-charge covers. A natural companion for `Foundation-0/continuum` is to specialize the ordered Gram sums to trace one in dimension three, account for the factors $2$ and $6$, and formalize the determinant and discriminant in Section 6. The geometric counting arguments remain separate.

## 10. Verification & Provenance

Python 3.14.8 ran `verify_maxwell_simple_caustic_and_3d.py` using only the standard library. Each of `python3 -I -B`, `python3 -I -O -B` and `python3 -I -B -W error` exited successfully and rejected all eight negative controls. Pairwise comparison against the first run found identical stdout bytes, including the final newline. The syntax tree contains zero `assert` statements. The grid digest covers the rational heights only. The equilateral and uniform tail checks appear separately in stdout.

To reproduce, run from the repository root:

```
for flags in "-I -B" "-I -O -B" "-I -B -W error"; do
  python3 $flags studies/maxwell-three-charge-simple-caustic/verify_maxwell_simple_caustic_and_3d.py | sha256sum
done
```

The three digests must agree with the stdout digest in the table below.

The hashes below identify the verifier, its output and the repository files used as reference configurations. Repository files use the Git blobs at [point-charges](https://github.com/Foundation-0/point-charges/tree/f798e93132987a5c9340405d378e36cabd423111) and [continuum](https://github.com/Foundation-0/continuum/tree/0a660aac0707e7ff9b3ae9bef9e82e2b8be41161). The exploratory numerical programs and earlier studies mentioned in Sections 1 and 3 are not part of this folder and are not covered by any hash here.

| Artifact | SHA-256 |
|---|---|
| `verify_maxwell_simple_caustic_and_3d.py` | `76d52e1fab948790733d9fd8aae9e5e7de57d08165b9939900178ca56acea319` |
| Verifier stdout, all three modes | `eca17849a63c4c3fd4ed405bbbc4dc9128a21d9dd1d5c6c8d8e3e2a598c38f2d` |
| 259 rational heights, serialized boxes | `b49fe133634ba3b07fb384738f0c187ef016748aa82419e102f9e16ffac23f34` |
| `POINT_CHARGES_N3_REPORT.md` | `eb1b4272e7c97b1a895b922abe615e1bb5607f175bfb0b4b76b684d7997df844` |
| `NOTE.md` | `8730c9a298643931e34010f114907fef52c93b8244e2e73b29bbaf1750e26589` |
| `n5-abk-bipyramid.json` | `2caf9ce94d367aa5f863ed1ad3300e2f19883cbdd16eb628e23fef258599ea35` |
| `CaelisContinuumInversion.lean` | `95c3013334ba394693863a0776915068fd04994fb98a404cdb94214db073c43f` |
| `VerifyAxioms.lean` | `beffbe6b59b0c3b09ea654d46bc5457d0c38cecebb601329ce1382f06efb4d0f` |

# Future-back unlocks: Riesz potentials of positive charges on a simplex

Source: B. Moran and D. Cordella, *Critical Points of Riesz Potentials of Positive Charges on a Simplex*,
[arXiv:2612.22234](https://arxiv.org/abs/2612.22234), [doi:10.5281/zenodo.25067638](https://doi.org/10.5281/zenodo.25067638).
Study thread: [Foundation-0/math0#134](https://github.com/Foundation-0/math0/issues/134).

This is a ledger, not a certificate. It records what reading the paper backwards from its open questions
established, what it falsified and what it leaves open, so that each item can become a certificate or a Lean
target here. The exact checks were run with a standalone rational-arithmetic verifier (no floating point in any
exact step, three isolated replays bit-identical); that verifier is not yet in this repository, and porting it
is the first item in the roadmap below. Labels:

- **exact**: a rational or symbolic identity, or a rational-interval (Krawczyk) proof;
- **sampled**: double-precision or 50-digit numerics, which give lower bounds and evidence only;
- **open**: not settled.

Notation follows the paper: $N$ charges $q_i>0$ at sites $a_i\in\mathbb{R}^D$,
$V_\alpha(p)=\sum_i q_i\|p-a_i\|^{-2\alpha}$, $d=\alpha+1$ and $r=\alpha/(\alpha+1)=1-1/d$. Here $\alpha=1/2$ is the
$1/|x|$ potential and $\alpha=(D-2)/2$ is harmonic in $\mathbb{R}^D$. $M_2(N)$ is the largest number of strict planar
minima that $N$ positive charges can have at a given $\alpha$.

## 1. Power-mean curvature: one exponent for the whole window

**$(-1/3)$-convexity for every $r\in(-1,3/2)$ (exact).** Write $|M_r''|$ in central moments $(m_1,z_2,z_3,s)$, where
$s=z_4-z_2^2-z_3^2/z_2\ge 0$ is the Hankel Schur complement. The mean shift $m_1$ enters $(\log|M_r''|)''$ and
$(\log|M_r''|)'$ with weights $1+r$ and $2-r$, and

$$\frac{(1+r)^2}{1+r}+\frac{(2-r)^2}{2-r}=3,$$

so Cauchy–Schwarz eliminates $m_1$ at the same exponent $1/3$ for every $r$. What remains is a shift-invariant
three-term sum of squares,

$$-3|M_r''|^{1/3}\left(|M_r''|^{-1/3}\right)''=(1+r)(3-2r)\,z_2+(2-r)(3-r)\frac{s}{z_2}+\frac{(1+r)(2-r)}{3}\frac{z_3^2}{z_2^2}>0,$$

which covers attractive Riesz potentials ($r<0$), the geometric mean ($r=0$), repulsive Riesz ($0<r<1$) and
convex $L_r$ norms ($1<r<3/2$) in one statement. Both ends are walls: at $r=-1$ every two-point
$|M_{-1}''|^{-1/3}$ is affine, at $r=3/2$ the coefficient $3-2r$ vanishes, and at $r=2$ one has
$(\log M_2'')''(0)=-3$. The exponent cannot be improved for any positively 1-homogeneous mean, because at small
dispersion $M''$ behaves like $c(1+m_1t)^{-3}$ and $(1+m_1t)$ is affine.

**Sharpened Lemma 6.1 (exact).** $(\log|M_r''|)''\ge(1+r)\,\mathbb{E}[y^2]$, replacing $\min(1+r,2-r)$. The cap $2-r$
came from discarding a compensating term at the split $r=1/2$. Splitting $\mathbb{E}[y^2]=m_1^2+z_2$ gives a
two-parameter bound that is sharp for every ratio $m_1^2/z_2$, with pure-variance constant $(1+r)(3-2r)$. As a
corollary $-M_r^{(4)}=\tfrac43(M_r''')^2/(-M_r'')+(-M_r'')[\cdots]>0$ on $(-1,1)$, which strengthens Proposition 7.3
and carries Lemma 6.2 to $r\le 0$.

**The paper's two proofs are incomparable (exact witnesses).** Proof 1 fails for $r<0$: at $r=-1/2$,
$k=(4/9,9/4)$ the Cauchy–Schwarz excess is $-78125/472392$ and the Lemma 5.2 excess is $-3125/15552$. Conversely,
strict concavity of $h=(-M'')^{-1/3}$ does not force $L''(0)+L''(1)>0$ at finite separation: $h(t)=\sqrt{1+99t}$ gives
$-3453255742253219919/3076318723599668690$.

## 2. Open Question 3: uniqueness fails as soon as $N>D+1$

**Square and rhombus double wells, for every $\alpha>0$ and $h>0$ (exact).** Sites $(\pm1,0),(0,\pm h)$ with weights
$(w,w,q,q)$. For small $0<y<h$ take

$$w=(1+y^2)^d,\qquad q=\frac{2y}{(h-y)^{1-2d}-(h+y)^{1-2d}},\qquad T=q\left[(h-y)^{-2d}+(h+y)^{-2d}\right].$$

Then $(0,\pm y)$ are equilibria with Hessian $2\alpha\,\mathrm{diag}(X,Y)$, $X=4d/(1+y^2)-2-T$ and
$Y=(2d-1)T-2+4dy^2/(1+y^2)$, and strict convexity of $t^{-2d}$ makes both positive. The centre loses transverse
stability at $q/w=h^{2d}/(2d-1)$. Rational witness at $\alpha=1/2$, $h=1$, $y=5/12$: $w=2197/1728$,
$q=14161/41472$, $(X,Y)=(25583,51650)/20111$. The minima are non-degenerate, so they persist under small
independent changes of shape and weights. Q3's uniqueness does not extend to dependent sites.

**Which fibre envelope carries the physics (exact).** On each affine fibre of the barycentric lift the paper's
$\Phi(p,\lambda)=G(\lambda)^{1/r}/D(p,\lambda)$ is strictly log-concave. So the supremum over the fibre sits at a
unique smooth interior Hölder-dual point $\Lambda(p)$, equals $\tfrac1\alpha\log V_\alpha(p)$ and has the inertia of the
physical Hessian; the infimum is pushed to the fibre boundary, becomes a minimum over Carathéodory sub-simplices
and develops triangulation-switch creases and $|t|^r$ cusps. With weights $(1,4,1,4)$ on the unit-radius square the
infimum already has two strict wells at $(-1/3,0)$ and $(0,-1/3)$, while full $F$ has fibre curvature $-32/3$ along
$v=(-1,-1,1,1)$.

**Fibre-deficit obstruction (exact).** For any non-simplex configuration and two PSD critical points $p_1\ne p_2$
(with $\lambda=\Lambda(p_1)$, $\mu=\Lambda(p_2)$, $\delta=\mu-\lambda$, $w=p_2-p_1$), Eqs. (3.5) and (5.13) still hold and force

$$\frac{\Delta_{\mathrm{fib}}(\lambda,\delta)}{d\,J(\lambda)}+\frac{\Delta_{\mathrm{fib}}(\mu,\delta)}{d\,J(\mu)}
>d^2\widetilde F_{\sup}(p_1)[w,w]+d^2\widetilde F_{\sup}(p_2)[w,w]+\frac{2(AB-C)^2}{C(1+A)(B+C)}>0.$$

On the tuned square the left side is $45775893482730000/1428495164352739\approx32.045$ and the right side
$2687100000/847691621\approx3.170$. The deficit vanishes identically when $\ker A=0$, which is exactly why the
simplex case $N=D+1$ is unique.

**Beyond $N-1$ minima.**

- Triangle plus a small centre charge ($N=4$): three strict minima and six saddles, nine equilibria in all, for
  every $\alpha>0$ (exact).
- Tetrahedron plus centre ($N=5$ in $\mathbb{R}^3$): four strict minima at $\alpha=1,2$ (exact). The pattern
  $N=D+2\Rightarrow D+1$ minima for $\alpha>(D-2)/2$ is argued in general and checked for $D=2,3$.
- Isotropic splitting: a small charge placed at a minimum with Hessian $\lambda I_2$ and cubic jet
  $c_1\cos\theta+c_3\cos3\theta$, $|c_1|<3|c_3|$, splits one minimum into three. Applied to the triangle-plus-centre at
  its isotropic weight this gives **five strict planar minima for $N=5$ at $\alpha=1$**, proved by rational-interval
  Krawczyk on five disjoint boxes. So $M_2(5)\ge5>N-1$ (exact).
- Seven charges (one split at each isotropic minimum): nine strict planar minima at $\alpha\in\{1/4,1/2,1\}$
  (sampled), consistent with $M_2(N)\ge2N-5$ (open).

## 3. Open Question 5: triangle caustics

**Incentre clearance (exact, already in the paper's framework).** At the incentre $S(I)=I_2/2$ for every triangle,
so the clearance from the critical curve is $\alpha^2/[4(\alpha+1)^2]>0$ for every $\alpha>0$.

**Equilateral triangle (exact).** The physical critical curve is one smooth oval with no cusps in $\lambda$ or $p$.
Additional cusps in the charge image are excluded because, after clearing denominators, the cubic remainder
leaves the constant $P\,d(3d-1)[3+d(1-z)]/H>0$. The three cusps of the charge image have preimages at
$s=(\sqrt{d^2+6d-3}-d-1)/2$ along each median and are ordinary.

**Contact-normal anti-conformal incentre theorem, all triangles (exact symbolic).** Let
$S_{\mathrm{aniso}}(p)=\sum_k\lambda_k(p)z_k^2$ with $z_k$ the unit directions to the sites, $r_{\mathrm{in}}$ the inradius and
$\Omega=\nu_1\nu_2\nu_3$ the product of the outward normals at the incircle contact points. At $I$, angle bisection
gives $z_k^2=\Omega\bar\nu_k$, and Minkowski's $\sum\ell_k\nu_k=0$ gives $S_{\mathrm{aniso}}(I)=0$. Differentiating:

$$\partial_pS_{\mathrm{aniso}}(I)=0,\qquad\partial_{\bar p}S_{\mathrm{aniso}}(I)=-\frac{\Omega}{r_{\mathrm{in}}},\qquad
\det DS_I=-\frac1{r_{\mathrm{in}}^2},\qquad Z_3(I)=-\frac{\Omega}{2r_{\mathrm{in}}}.$$

The map is purely anti-conformal at $I$. As $\alpha\to0^+$ the caustic near $I$ is the incircle scaled by $r$,
and the cusp cubic tends to $-\frac1{3r_{\mathrm{in}}}\mathrm{Re}(e^{-3i\psi}\Omega)$, a pure third harmonic. So **every
non-degenerate triangle has exactly three ordinary ($A_3$) cusps for all sufficiently small $\alpha>0$**, at
$\psi_m=\arg\Omega/3+\pi/6+m\pi/3$. The all-$\alpha$ statement for non-equilateral triangles is open; 40/40 scans
across eight extreme triangles for $\alpha\in[0.01,19]$ found three (sampled).

## 4. Higher dimensions

**Isotropic simplices (exact).** A $D$-simplex has an interior point with $S(p_*)=I_D/D$, equivalently a flat
harmonic equilibrium at $\alpha=(D-2)/2$, iff its squared edges obey the rank-one law
$d_{ij}^2=\tfrac c2[(2t_i+1)(2t_j+1)-1]$ with $\sum t_i/(1+t_i)=1$. The locus has codimension $(D-2)(D+1)/2$: zero for
triangles, two for tetrahedra, five in $\mathbb{R}^4$.

- **Super-harmonic no-minimum gap.** Every non-isotropic $D$-simplex with $D\ge3$ has
  $\alpha_{\mathrm{crit}}=1/(2\lambda_*)-1>(D-2)/2$ strictly, so on $((D-2)/2,\alpha_{\mathrm{crit}}]$ the potential is
  subharmonic yet has no local minimum for any positive weights. Example: $(0,0,0),(1,0,0),(0,2,0),(0,0,5)$ has
  $\alpha_{\mathrm{crit}}\approx1.4604$.
- **A centre distinct from the incentre.** Among trirectangular tetrahedra $(0,0,0),(1,0,0),(0,1,0),(0,0,h)$ the
  rank-one obstruction reduces to $1-h^2=0$. At $h=1$ the isotropic centre has origin weight
  $\lambda_0=(\sqrt{13}-3)/2\approx0.3028$, the incentre $\sqrt3/(3+\sqrt3)\approx0.3660$.

**Flat tetrahedra and the $D_{2d}$ wall.** For the flat family $X_i=u_iB_i/(1-u_i^2)$,
$q_i=u_i^3/\sqrt{1-u_i^2}$ in $\mathbb{R}^3$, all $(1-u_i^2)$ factors cancel in the cubic jet on $u^\perp$:
$P_3(y)=\tfrac53\sum y_i^3/u_i-|y|^2\sum y_i/u_i$. On the whole curve $u=(a,a,b,b)$, $\nabla_{u^\perp}P_3$ vanishes
identically along two lines (exact), absorbing two companions into the origin. The nine "two-companion" records
in the published `flat_boxes.json` all hug this wall; 50-digit refinement finds the third companion (smallest
$|p|=6.039\times10^{-7}$), so 120/120 non-regular flat tetrahedra have three companions of index $+1$ (sampled, with
rational-interval enclosures for the boxed roots). Parity explains the count: $\nabla P_3$ is an even map, an even
map $S^2\to S^2$ has degree zero, so companion indices must sum to $+3$.

**Regular 4-simplex: ten companions (exact).** In even dimension an even map can carry non-zero even degree. For
$D=4$, $N=5$, $\alpha=1$, each of the ten edge-midpoint rays $p_{ij}=t_*(v_i+v_j)$ carries a non-degenerate companion at
the real root of $9t^3-6t^2+13t-3=0$ (discriminant $-57375$, $t_*\in[31/125,249/1000]$), of Morse index 3 and
topological index $-1$. The flat origin therefore has index $+6$, and $+6-10=-4=1-N$.

## 5. Next strikes

| Target | Question | Kill gate |
|---|---|---|
| Port the verifier | Add the rational verifier and certificate for §§1–4 under `studies/` | Three isolated replays bit-identical |
| $M_2^{\mathrm{convex}}(4)$ | Are convex planar quadrilaterals capped at two strict minima? 192 targeted kite, rhombus and near-triangle tests reached two | A convex 4-gon with three strict minima |
| Scalene caustics | Extend the equilateral cubic-remainder argument to every triangle and every $\alpha$, i.e. no physical cusps and exactly three charge-image cusps | An isolated extra zero of the null-direction cubic $\sum\lambda_i[3a_i/R_i-2(d+1)a_i^3/R_i^2]$ |
| $k$-face companion law | Regular tetrahedron: no companions; regular 4-simplex: ten on edge rays. Is there a general-$D$ law for companions on $k$-face rays, with indices fixed by the parity $(-1)^D$? | A regular simplex whose companions sit off every face ray |
| Lean 4, pure `Init` | The $(-1/3)$ sum of squares as a polynomial identity in $(r,m_1,z_2,z_3,s)$; the three separation rationals; the square double-well witness; $1-h^2=0$; the $D_{2d}$ zero-line identity; the 4D cubic enclosure; the $M_2(5)\ge5$ Krawczyk boxes | No `sorry`; axioms within `propext` and `Quot.sound` |

The 2D results connect to the three-charge incentre work in [#26](https://github.com/Foundation-0/point-charges/pull/26)
and the counting questions in [#3](https://github.com/Foundation-0/point-charges/issues/3) and
[#5](https://github.com/Foundation-0/point-charges/issues/5), but nothing here changes those counts.

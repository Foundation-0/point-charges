# Future-back unlocks: Riesz potentials of positive charges on a simplex

Sean Moran and Francesco Cordella, *A sharp four-equilibrium bound for three positive Riesz charges and uniqueness of the minimum on a simplex*,
[arXiv:2612.22234](https://arxiv.org/abs/2612.22234), [doi:10.5281/zenodo.25067638](https://doi.org/10.5281/zenodo.25067638).
See [the study and exact checks](https://github.com/Foundation-0/math0/pull/134).

The [proofs](https://github.com/Foundation-0/math0/blob/2f45c66e8cc6906e65b18f8af6d4c9761106b6c3/studies/riesz-simplex-open-questions/RIESZ_CLASSIFICATION.md) and [rational boxes](https://github.com/Foundation-0/math0/blob/2f45c66e8cc6906e65b18f8af6d4c9761106b6c3/studies/riesz-simplex-open-questions/RIESZ_BOUNDARY.md) accompany this ledger. Exact results have an argument or an enclosure. Sampled counts leave open whether more roots exist.

Through §4 we follow the paper with $N$ charges $q_i>0$ at sites $a_i\in\mathbb{R}^D$,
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

## 2. Open Question 3 and the first dependent case

**Square and rhombus double wells, for every $\alpha>0$ and $h>0$ (exact).** Sites $(\pm1,0),(0,\pm h)$ with weights
$(w,w,q,q)$. For small $0<y<h$ take

$$w=(1+y^2)^d,\qquad q=\frac{2y}{(h-y)^{1-2d}-(h+y)^{1-2d}},\qquad T=q\left[(h-y)^{-2d}+(h+y)^{-2d}\right].$$

Then $(0,\pm y)$ are equilibria with Hessian $2\alpha\,\mathrm{diag}(X,Y)$, $X=4d/(1+y^2)-2-T$ and
$Y=(2d-1)T-2+4dy^2/(1+y^2)$, and strict convexity of $t^{-2d}$ makes both positive. The centre loses transverse
stability at $q/w=h^{2d}/(2d-1)$. Rational witness at $\alpha=1/2$, $h=1$, $y=5/12$: $w=2197/1728$,
$q=14161/41472$, $(X,Y)=(25583,51650)/20111$. The minima are non-degenerate, so they persist under small
independent changes of shape and weights. Q3's uniqueness does not extend to dependent sites.

**Which fibre envelope carries the physics (exact).** On each affine fibre of the barycentric lift the paper's
$\Phi(p,\lambda)=G(\lambda)^{1/r}/D(p,\lambda)$ is a strictly concave numerator divided by a positive affine denominator. Its maximum on the fibre is smooth and interior. At equilibrium the unrestricted Hölder optimiser lies on the prescribed fibre and the restricted maximum has the inertia of the physical Hessian. The **unrestricted** logarithmic envelope equals $\tfrac1\alpha\log V_\alpha(p)$. The infimum is pushed to the fibre boundary, becomes a minimum over Carathéodory sub-simplices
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

- Triangle plus a small centre charge ($N=4$): at least three strict minima, for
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

The map is purely anti-conformal at $I$. As $\alpha\to0^+$ the physical oval has leading radius $r\,r_{\mathrm{in}}$. The cusp cubic tends to $-\mathrm{Re}(e^{-3i\psi}\Omega)/(3r_{\mathrm{in}})$. Its zeros at $\psi_m=\arg\Omega/3+\pi/6+m\pi/3$ are simple and persist under small positive changes of exponent. The [global argument](#why-the-entire-oval-stays-regular) below extends this count to every positive exponent.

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
rational-interval enclosures for the boxed roots). When the cubic gradient has no zeros on the sphere, normalising it gives an even
map $S^2\to S^2$ of degree zero, so companion indices must sum to $+3$.

## 5. What changed when we followed the critical curve?

### Three minima with all four sites on the hull

I had found at most two wells in 192 convex tests. In the distance convention $U_\alpha=\sum q_i|p-a_i|^{-\alpha}$, take $\alpha=12$, vertices $(1,0),(0,7),(-1,0),(0,-40)$ and charges $1,2263557000,1,197560550000000000000$ in that order. Two wells are reflected near $(\pm0.03,1.10)$ and the third is on the axis near $(0,-0.34)$.

The [rational enclosures](https://github.com/Foundation-0/math0/blob/2f45c66e8cc6906e65b18f8af6d4c9761106b6c3/studies/riesz-simplex-open-questions/RIESZ_BOUNDARY.md) also give three strict minima at $\alpha_*=12484029160831/2^{40}\approx11.35415838$, the lowest certified example here. Prescribing the reflected pair determines the two effective pole weights linearly. A distant pole then supplies a finite force with very little curvature. All three boxes pass strict hull, Krawczyk and positive Hessian tests. Hence $M_2^{\rm convex}(4)\ge3$ at these exponents. The feasible set is open, so its infimum is strictly below $\alpha_*$. Its value and the Coulomb case are open.

### Every face ray of a regular simplex

Continue to use the distance exponent $\alpha$, with $s=\alpha+2$ and $n=D+1$. For equal charges $\lambda_i(C-2\lambda_i)^{s/2}$ is constant across vertices, where $C=1+\sum\lambda_i^2$. This function increases then decreases, so away from the centre there are two barycentric levels. If $m$ vertices have the higher level, write $\ell=n-m$ and $p=t\sum_{i\in I}v_i$ in the centred simplex, $0<t<1/m$. Each of $\binom nm$ rays has the same equation

$$
\left(\frac{D+2mt+m\ell t^2}{D-2\ell t+m\ell t^2}\right)^{s/2}
=\frac{1+\ell t}{1-mt}.
$$

* Vertex rays have one ascending root for $2<s<D$, otherwise none.
* For $2\le m<n/2$, let $\sigma_m$ be the minimum over $t$ of twice the log of the right side divided by the log of the base on the left. The thresholds increase strictly with $m$ and lie between 2 and $D$. Below the threshold there are no roots, at equality one fold, above it but below $D$ two roots in ascending then descending order. At and above $D$ one descending root remains.
* For $m\ge n/2$, $m<n$, there is just one descending root when $s>D$ and none otherwise.

The Morse indices are $\ell-1$ on an ascending crossing and $\ell$ on a descending one. A fold has zero degree. The centre is a minimum exactly for $s>D$. At equality the descending families remove just the terms $2\le m\le j=\lfloor D/2\rfloor$ from the degree budget $(-1)^D(1-n)$. Pascal's identity leaves $(-1)^{D+j}\binom Dj$ at the flat origin. In the plane the harmonic case uses the normalised logarithmic limit.

**Correction in dimension four.** The ten companions on rays towards edge midpoints occur at $\alpha=D-2=2$, hence $s=4=D$. The earlier exponent one referred to squared distance. The unique real root of $9t^3-6t^2+13t-3=0$ gives ten Morse-index-three points, so $+6-10=-4$. At Coulomb $\alpha=1$, $s=3$, only five vertex companions surround the central maximum. The [ray proof](https://github.com/Foundation-0/math0/blob/2f45c66e8cc6906e65b18f8af6d4c9761106b6c3/studies/riesz-simplex-open-questions/RIESZ_CLASSIFICATION.md) derives the full count by counting sign changes of a polynomial derivative numerator.

### Why the entire oval stays regular

As in the ray calculation, $\alpha$ is the exponent of **distance**. Put $d=1+\alpha/2$, $w_i=a_i-p$, $R_i=|w_i|^2$ and $Z=\sum\lambda_i w_i/\bar w_i$. The equilibrium charges are $q_i=\kappa\lambda_iR_i^d$. Since the trace-one frame has eigenvalues $(1\pm|Z|)/2$,

$$
\frac{\det H}{(\alpha\kappa)^2}=(d-1)^2-d^2|Z|^2.
$$

What seemed special to the incentre is part of an orientation inequality on the whole open triangle. Interpolate $w_i/\bar w_i=Z+bw_i+c\bar w_i$. For twice-area $A$ and $J=\sum\lambda_iR_i$, Cramer's rule and the signed area of the three doubled directions give

$$
\frac{|b|^2}{|c|^2}=1-\frac{4A^2\lambda_1\lambda_2\lambda_3}{J^2}<1.
$$

Consequently $2Z\bar c$ dominates the remaining terms in $\partial_p|Z|^2=2Z\bar c+|Z|^2\bar b-c\bar Z^2$ wherever $0<|Z|<1$. The level $|Z|=(d-1)/d$ is regular. The modulus tends to one at the boundary. All its zeros are simple and orientation reversing. Compact sublevels flow into one another between any two positive levels below one, so two separate components near zero could never join in the connected triangle. There is **one smooth physical oval and no physical cusps**.

Why three cusps in the charge image? In doubled angles the Hessian null line winds $-1$ and the tangent winds $+2$. The fourth derivative of the power mean along the kernel chord is strictly negative. With the transverse variable eliminated, the contact derivative is $F_{yyyy}-3F_{xyy}^2/F_{xx}<0$ for the log quotient $F$ in the [proof](https://github.com/Foundation-0/math0/blob/2f45c66e8cc6906e65b18f8af6d4c9761106b6c3/studies/riesz-simplex-open-questions/RIESZ_CLASSIFICATION.md). Each tangency therefore contributes $-1$, giving **three ordinary image cusps for every nondegenerate triangle and every positive exponent**. The deltoid describes a rescaled limit. The count holds at finite exponents.

## 6. Further questions

| Target | Question | Decisive test |
|---|---|---|
| Port the verifier | Add the rational verifier and certificate for §§1–4 under `studies/` | Three isolated replays bit-identical |
| Convex four-site configurations | Is the infimum of exponents allowing three minima zero? | A family tending to zero or a uniform exclusion |
| Regular simplices | Which companion counts survive loss of symmetry? | Resolve the splitting of the flat centre |
| Lean 4, pure `Init` | The $(-1/3)$ sum of squares as a polynomial identity in $(r,m_1,z_2,z_3,s)$; the three separation rationals; the square double-well witness; $1-h^2=0$; the $D_{2d}$ zero-line identity; the 4D cubic enclosure; the $M_2(5)\ge5$ Krawczyk boxes | No `sorry`; axioms within `propext` and `Quot.sound` |

The 2D results connect to the three-charge incentre work in [#26](https://github.com/Foundation-0/point-charges/pull/26)
and the counting questions in [#3](https://github.com/Foundation-0/point-charges/issues/3) and
[#5](https://github.com/Foundation-0/point-charges/issues/5), but nothing here changes those counts.

## 7. Three minima on a convex pentagon, four on a convex heptagon

The five-site example in §2 used an interior charge. What if every site has to be an exposed vertex? For **every $\alpha>0$** there is a strictly convex pentagon with positive charges and three nearby strict minima. Seven exposed sites suffice for four. The configurations can depend on the exponent.

The useful freedom is the transverse motion. Keep reflection across the vertical axis, let $G=(U_\alpha-1)/\alpha$ for unit total charge and solve $G_y=0$ along $y=u x^2+O(x^4)$. At horizontal degeneracy $G_{yy}=\alpha$. The reduced fourth derivative is $G_{xxxx}-3G_{xxy}^2/\alpha$. With $u=1/2$ the first four moments of the vertical coordinate give a positive sextic on one vertical site and two reflected pairs. With $u=-1/2$ two further moments cancel the sextic and its transverse correction, giving a positive octic on one vertical site and three pairs. The lower even derivatives can then be varied independently.

Keeping both reflections on the unit circle costs eight sites for the positive octic. The literal order-three Kac–Murdock–Szegő progression already fails the quartic condition. The interval moment construction survives. The [proof and moment rules](https://github.com/Foundation-0/math0/blob/e0c88edb4023df6e6920021ec6abca2d0471b6dc/studies/riesz-tao-braid-transcendence/FOLDS_AND_POLYGONS.md) distinguish the minimum for that construction from the unrestricted question. The four-site searches still give no universal exponent barrier.

**What disappears at zero?** The logarithmic potential is harmonic off the sites, so no strict local minimum survives. For the raw potential the trace is $\alpha^2\sum q_i|p-a_i|^{-\alpha-2}$. Along the specified sextic perturbation with separation parameter $\epsilon=\alpha$, the larger eigenvalue is asymptotic to $\alpha^2$ at all three wells. On five and six sites the smaller eigenvalue has order $\alpha^5$ and the adjacent saddle heights above the wells have order $\alpha^7$. On the fixed eight-site rule the orders are $\alpha^6$ and $\alpha^8$. The rates depend on the perturbation path.

The [rational verifier](https://github.com/Foundation-0/math0/blob/e0c88edb4023df6e6920021ec6abca2d0471b6dc/studies/riesz-tao-braid-transcendence/verify_folds_and_polygons.py) checks positive charges, strict convexity and 68 minimum boxes across 20 configurations at $\alpha\in\{1/2,1,2,4\}$. Switching those same rational data to the logarithmic kernel gives 20 certified saddle boxes near the origin.

### Which fold arithmetic transfers?

The equal-weight simplex interior onsets in §5 are transcendental. Keeping the exponent fixed and varying a rational relative charge changes the question. At $D=8,m=2$ the ratio $7/8$ gives a fold at $s=6$. At $D=4,m=2,s=4$ the cubic for the required charge has no root modulo seven. For fixed group sizes the rational fold exponents obtainable with rational weights form a locally finite set. The [finite Lean checks](https://github.com/Foundation-0/math0/blob/e0c88edb4023df6e6920021ec6abca2d0471b6dc/studies/riesz-tao-braid-transcendence/FoldArithmetic.lean) cover the denominator sieve and eight modular obstructions for equal weights. Gelfond–Schneider enters separately.

For dimensions 3 through 24 the [certificate](https://github.com/Foundation-0/math0/blob/e0c88edb4023df6e6920021ec6abca2d0471b6dc/studies/riesz-tao-braid-transcendence/FOLDS_AND_POLYGONS_CERT.json) covers 594 face-ray types. There are 77 cross-polytope and 169 cube interior onsets. Each is an ordinary fold isolated in an interval of width $2^{-42}$ in $d=s/2$ excluding every reduced denominator through 10,000. The extra distance levels leave their transcendence unresolved.

## 8. How many minima can we bring together on the circle?

Fix the distance exponent $\alpha>0$ of §7, an integer $m\ge3$ and any radius $\eta>0$. There are **$2m-1$ exposed sites on the unit circle with positive charges and $m$ strict minima in a ball of radius $\eta$**. We can retain one reflection. Keeping both reflections, $2m$ sites suffice.

I had expected the sign of the next even derivative to decide the whole question. With both reflections it does. Squaring the horizontal coordinate gives a beta moment problem and a positive quadrature error of exactly the order needed. With one reflection the bend that gave a positive sextic already gives the wrong decic sign at $\alpha=2$. Changing it to $1/4$ works for order ten throughout the positive half-line. For arbitrary orders we can move the first three or four wells towards a short arc. A pair of charges in a gap produces another minimum, and repeating the insertion across the reflection adds two minima at a time while preserving the old ones.

The [proof](https://github.com/Foundation-0/math0/blob/623918c5a3b3162be417097053e7bec425a81817/studies/riesz-tao-braid-transcendence/CONVEX_POLYGONS.md) separates this construction from unfolding a single centred flat point. That stronger centred construction works with one reflection for every fixed $m$ near zero, and for $m=3,4,5$ at every positive exponent. Extending the centred sign proof beyond order ten remains open here. The rank bounds apply to the prescribed moments.

For the centred families with nonzero limiting leading coefficient, the small eigenvalue and adjacent saddle height in the raw potential have powers $2m-1$ and $2m+1$ along $\epsilon=\alpha$. In particular the movable octic gives $7,9$ and the decic $9,11$. The [rational certificate](https://github.com/Foundation-0/math0/blob/623918c5a3b3162be417097053e7bec425a81817/studies/riesz-tao-braid-transcendence/CONVEX_POLYGONS_CERT.json) encloses 40 strict minima on eight nine- and ten-site polygons at $\alpha=1/2,1,2,4$. All vertices have unit radius exactly.

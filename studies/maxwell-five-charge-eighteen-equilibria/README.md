# Five equal charges, eighteen equilibria

Ahraz Arifuddin

Put unit charges at $(1,0,0)$, $(-1/2,\pm\sqrt3/2,0)$ and $(0,0,\pm a)$.
At $a=28/25$ the field has **at least 18 distinct nondegenerate zeros**.
That clears Maxwell's proposed bound $(5-1)^2=16$ by two.

| Orbit | Number at 28/25 | Number at 2 | Field index per zero |
|---|---:|---:|---:|
| Origin | 1 | 1 | +1 |
| Axis away from origin | 2 | 2 | −1 |
| Equatorial | 3 | 3 | −1 |
| Smaller off-plane | 6 | — | +1 |
| Larger off-plane | 6 | — | −1 |
| Certified | 18 | 6 | |

The control changes only the height. Six certified boxes fall below 16.
The gap of 12 counts certificates. A global upper bound at either height
would require excluding roots elsewhere. The two six-point orbits cancel
in the index sum, which shows exactly why degree alone cannot do that job.

## Sign and trace

Write $\Phi=\sum 1/r$, $E=-\nabla\Phi$, $J=DE$. A displacement $x$ contributes
$(3x_i x_j-r^2\delta_{ij})/r^5$ to the potential Hessian. Its diagonal
numerators sum to $3\sum x_i^2-3r^2=0$ away from a site.
This holds term by term. In a nonzero symmetric trace-free Hessian, any
nonzero diagonal forces both signs. With zero diagonal, take a nonzero
mixed entry and test $e_i+e_j$ and $e_i-e_j$. Taylor's theorem then gives
a saddle at every nondegenerate equilibrium.

The equatorial second moments are $(3/2,3/2,0)$. Mixed terms cancel.
The poles add $(2,2,-4)/a^3$ to the field diagonal. Thus

$$J_{xx}=J_{yy}=2/a^3-3/2,\qquad J_{zz}=3-4/a^3.$$

At $28/25$ the two distinct entries are $-839/10976$ and $839/5488$.
At $2$ they are $-5/4$ and $5/2$. Twice the first plus the second vanishes
in each case. Both heights lie above $a_c^3=4/3$ in cubed units since
$3\cdot21952>4\cdot15625$ and $3\cdot8>4$. The origin sign change
does not explain the difference between the two lists.

## How to check one box

Work in $y=0$ with coordinates $(u,z)$. Reflection kills the missing field
component. The two equatorial sites at $u=-1/2$ have squared transverse
offset $3/4$. Count them twice. All squares have half-width $h=1/2000$.
The [certificate](MAXWELL_FIVE_CHARGE_18_CERT.json) lists their endpoints
in table order, taking positive $z$ for each reflected pair.

1. For the center and the full square, enclose each squared distance $s$.
   Check $0<L^2\le s_{\min}\le s_{\max}\le U^2$ with $0<L\le U$.
   The four brackets in each group follow the vertex, pair, upper pole,
   lower pole order. Divide the stored integers by $D=10^{10}$.
   Bound $r^{-k}$ between $U^{-k}$ and $L^{-k}$ for $k=3,5$.
2. Let $F=(E_u,E_z)$ and $P$ be the symmetric matrix stored as
   $(P_{11},P_{12},P_{22})$. Check invertibility. For $G=PF$ and
   $M=P\,DF(X)$ on the square centered at $c$, each row passes

   $$h\inf M_{ii}>|G_i(c)|+h\sup|M_{ij}|,\qquad j\ne i.$$

   Integrate along the segment from the center to either face.
   The diagonal term dominates on both faces, giving strictly negative
   and positive signs respectively. Poincaré–Miranda gives a zero.
   The same strict row dominance holds for the averaged derivative
   between any two points, so the zero is unique in this square.
   For axis and equatorial boxes $P$ is diagonal. Restricting the signs
   to the symmetry line gives the one-dimensional bracket directly.
3. Reflection splits off $J_{yy}$. Check the sign of
   $J_{yy}(J_{uu}J_{zz}-J_{uz}^2)$ throughout the square. For this
   trace-free nonsingular matrix, positive determinant means Morse index
   two for $-\Phi$, negative means one.
4. Rotate by thirds of a turn and reflect in $z=0$. In coordinates
   $(2x,2y/\sqrt3,2z)$ the horizontal centers are $(2u,0),(-u,u),(-u,-u)$.
   Enlarge each image to a cube of half-width $2h$. For center differences
   $d_i$ sum $\max(0,|d_i|-4h)^2$ with weights $(1,3,1)$.
   Strict positivity separates all 153 pairs. Use $2h$ against each site.
   The cubes serve only for separation. Uniqueness applies in the mirror square.

Each charge has outward degree one and the field on a large sphere
has degree one. The Poincaré–Hopf balance for the field is therefore
$1-5=-4$. Both lists give that sum.

## Replay

Run from this directory with Python 3 and Lean 4.36.0.

```sh
./verify.sh
cd lean
lake build
lake env leanchecker --fresh MaxwellFive
```

[MaxwellFive.lean](lean/MaxwellFive.lean) imports only Init. It checks the
cleared trace and saddle algebra, origin coefficients, distance brackets,
interval inequalities, determinant signs, separation and counts. Each
theorem has an axiom query. Inverse powers round outward at scale $10^{20}$.
The field and derivative carry additional factors $D$ and $D^2$ respectively.
The Python replay uses fractions and integer square roots at scale $10^{15}$
for its own bounds. It compares three isolated runs byte for byte.

The analytic steps above use differentiation, interval inclusion, the
mean value argument, Poincaré–Miranda and degree theory on paper.
The Lean module verifies their finite arithmetic inputs.

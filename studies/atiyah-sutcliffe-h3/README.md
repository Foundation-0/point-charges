# Exact Atiyah–Sutcliffe determinants in Euclidean and hyperbolic space

Ahraz Arifuddin

For a regular simplex of hyperbolic edge length $d$, put $y=\tanh(d/2)$.
The triangle and tetrahedron give

$$
D_3=1+\frac{(1-y)^3}{8},\qquad
D_4=\left(1+\frac{(1-y)^3}{4}\right)^2.
$$

Both decrease strictly towards 1 as the vertices approach the ideal boundary.
At zero curvature they give $9/8$ and $25/16$. The tetrahedral face comparison
$D_4^2/D_3^4$ decreases from $10000/6561$ to 1. Indeed, its fourth root is
$(1+2u)/(1+u)$ with $u=(1-y)^3/8$. These results concern regular simplices.
The other four-point checks cover individual configurations.

## Normalisation

Write $[u,v]=u_1v_2-u_2v_1$. For each outgoing spinor $(a,b)$ multiply
the row polynomial by $bt-a$. Order coefficients by descending degree and
divide the determinant by the product of $[s_{ij},s_{ji}]$ over $i<j$.
Each spinor occurs once above and below the line, so rescaling a lift cancels.
The two-point determinant is 1 whenever the bracket is nonzero. Reversing
the sign of the denominator gives a control below 1.

For a ball point $p$, lift to $X=(1+|p|^2,2p)/(1-|p|^2)$ with time negative
in the Lorentz form. Set $c=-\langle X_i,X_j\rangle$. The future null ray is

$$
N=X_j-(c-\sqrt{c^2-1})X_i.
$$

Divide the spatial part by the time component to obtain $u$.
Use $(u_x+i u_y,1+u_z)$, with $(1,0)$ at the south pole.
Scaling all points by $\epsilon$ gives leading term
$2\epsilon(|p_j-p_i|,p_j-p_i)$ in $N$, hence the Euclidean directions.
Points on a diameter give 1 for two, three and four vertices.

## Triangle bounds

Place the vertices at $0,c,w$ with $|w|=b$ and $|w-c|=a$.
The forward lifts have affine coordinates $1,w/b,(w-c)/a$.
For the three rows with spinors $AB,CD,EF$, multilinearity gives the numerator
$[A,C][B,E][D,F]+[B,D][A,F][C,E]$. The verifier checks all 64 basis inputs.
After clearing $8abcw(w-c)$, the difference between the normalised determinant
and $1+T/(8abc)$ factors through $cw^2+(a^2-b^2-c^2)w+b^2c=0$.
The polynomial check uses six values per variable for total degree at most five.

$$
T=(a+b-c)(a+c-b)(b+c-a),\qquad
abc-T=(a-b)^2(a+b-c)+c(a-c)(b-c).
$$

For $a\ge b\ge c>0$ and $a\le b+c$, both $T$ and the displayed remainder
are nonnegative. The lower equality requires $a=b+c$ and the upper equality
requires $a=b=c$. The triple $(3,1,1)$ violates the lower bound.

## Regular simplices and integral witnesses

Use the four sign vectors with coordinate product 1. For ball vertices $rv_i$,
$y^2=8r^2/((1-3r^2)^2+8r^2)$. For the equatorial triangle of radius $r$,
$y^2=3r^2/(1+r^2+r^4)$. Triangles of the same edge length are congruent.

In Klein coordinates the tetrahedral vertices are $yv_i/s$ with
$s=\sqrt{2+y^2}$. Extending each chord to the sphere gives the endpoint
$(y(v_i+v_j)+v_j-v_i)/(2s)$. Clearing $s$ makes each spinor linear in
$y,s$. The determinant identity after multiplication by its denominator
has degree at most $12+6=18$. Reduction by $s^2=2+y^2$ leaves $P(y)+sQ(y)$.
Testing both signs of $s$ at 19 distinct values forces both polynomials to vanish.

At $y=1/2$ the Klein vertices are $v_i/3$. The integral lifts and their images
under the matrix with rows $(1,i)$ and $(1,1+i)$ give identical entries below.

| Vertices | Numerator | Denominator | Ratio |
|---|---:|---:|---:|
| 3 | $-1300(1+i)$ | $-1280(1+i)$ | $65/64$ |
| 4 | $-6969600$ | $-6553600$ | $1089/1024$ |

## Verification scope

The standard-library verifier uses rational coefficients on products of prime
square roots and $i$. It writes a deterministic certificate beside the source.
The three isolated runs, including optimisation and warnings as errors, each
pass 2,183 checks. The checksum manifest covers the source, certificate,
proof package and licence.

The Pure Init package pins Lean 4.36.0. It proves the integer Schur identity,
bounds and equality criteria, Gaussian determinant multiplicativity, bracket
covariance, cross-ratio and cyclic pairing invariance, and two-point normalisation.
It recomputes both rows of the table by coefficient determinants before and after
the transformation. The Lorentz construction and polynomial grid checks belong
to the verifier. All 34 study theorems and 143 arithmetic theorems have empty
axiom lists.

The arithmetic file combines and trims the Apache-2.0
[CoreInit sources](https://github.com/Foundation-0/ground0/tree/3c9ba3520925990f0092f0725527ed67ca8562c3/theorems/barba-completion-dyadic-extremal/CoreInit).
The accompanying licence is in `lean/LICENSE-CoreInit`.

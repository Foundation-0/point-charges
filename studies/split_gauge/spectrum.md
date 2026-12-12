# Certified tangent spectra

Each row of [spectrum.tsv](spectrum.tsv) specifies a dimension, a parameter
and an exponent. Each pair `v:r` certifies exactly $r$ eigenvalues inside
$[(v-1)/10^7,(v+1)/10^7]$, counted with multiplicity. A bin can enclose
several distinct eigenvalues. All bins in a row are disjoint. The sum of
counts is $2^m(m-1)$, including variations that break antipodal symmetry.

Here are the negative counts. The zero column applies to all five exponents.
The remaining eigenvalues are positive. The parameter “minimum” follows
the [one-parameter minimiser](energy.md) as the exponent changes.

| $m$ | parameter | log | 1 | 2 | 4 | 6 | zero |
|---|---|---|---|---|---|---|---|
| 3 | $1/6$ | 4 | 4 | 4 | 4 | 4 | 0 |
| 3 | minimum $0$ | 2 | 2 | 2 | 2 | 2 | 3 |
| 4 | $1/6$ | 16 | 16 | 16 | 16 | 16 | 0 |
| 4 | minimum $t_4^*$ | 6 | 6 | 6 | 6 | 6 | 6 |
| 5 | $1/6$ | 38 | 38 | 38 | 38 | 38 | 0 |
| 5 | minimum | 37 | 37 | 37 | 37 | 35 | 0 |
| 6 | $1/6$ | 128 | 122 | 122 | 113 | 113 | 0 |
| 6 | minimum | 110 | 110 | 110 | 110 | 101 | 15 |
| 6 | $t_6^*$ | 116 | 116 | 116 | 116 | 116 | 0 |

A Hessian at a point with nonzero gradient need not vanish on rotations.
We use the term *saddle* only at a stationary point.

## Transitions on the six-cube

The following open intervals each contain a change of inertia. Counts at
the two rational endpoints are certified separately.

| parameter | interval of $s$ | negative counts |
|---|---|---|
| $1/6$ | $(17388156,17388157)/2^{25}$ | 128 to 122 |
| $1/6$ | $(103981656,103981658)/2^{25}$ | 122 to 113 |
| minimum | $(369047,369048)/2^{16}$ | 110 to 101 |

In the last row the number of zero modes at either endpoint is 15.
The minimiser varies continuously, so some additional tangent eigenvalue
must vanish inside this interval. This is a change in the Morse index
modulo rotations even while the curve minimum remains strict.
The checks establish net changes. They do not establish that each
interval contains only one crossing or exclude crossings elsewhere.

## Tangent formula and stationarity

For $z=x\cdot y$, along sphere geodesics with velocities $u,v$ the pair
contributes the quadratic form

$$
f''(z)(u\cdot y+x\cdot v)^2+
f'(z)\left(2u\cdot v-z(\|u\|^2+\|v\|^2)\right).
$$

Write $q=2-2z$. Then $f'=s q^{-1-s/2}$, with $f'=q^{-1}$ in
the log case, and $f''=(s+2)f'/q$ taking $s=0$ for log.
In particular this includes the curvature term even at a noncritical point.

At $m=3,t=0$ vertex stabilisers force the gradient to be radial.
In even dimensions parity-preserving sign flips together with exchanging
the coordinate halves and flipping one sign act transitively on vertices.
The stabiliser of the positive vertex includes all permutations within
each half. Its fixed tangent space is one-dimensional, spanned by the
velocity along the curve. The full tangent gradient is equivariant,
so a zero curve derivative implies full stationarity. This reasoning
also shows that the derivative of one vertex's total interaction along
the curve has the same sign as the energy derivative. The verifier
independently rechecks the bounding slopes of the minimiser brackets
using that vertex, including in dimension five where the final sign
is free.

At a stationary point rotation invariance puts every infinitesimal
rotation in the Hessian kernel. The points span the ambient space
(the frame operator is diagonal with positive diagonal by sign symmetry,
or use cube symmetry at $m=3,t=0$). Thus there are $m(m-1)/2$
independent rotations. Exactly this many eigenvalues lie in the zero
bin. All of them are therefore exactly zero.

## Smaller matrices with the same combined spectrum

Represent signs by bit strings. For parity $p$ let $x_p$ be the vector
of positive magnitudes. The first $m-1$ columns of the reflection with
normal $x_p+e_m$ give an orthonormal tangent frame. Transport it by
coordinate sign changes to each vertex. In these coordinates the Hessian
block joining $\sigma$ and $\sigma r$ depends only on $p$ and the
relative signs $r$. Call it $B_{p,r}$, including the summed diagonal
block for $r=1$.

On the subgroup preserving parity, choose one representative $\chi$ of
each character by omitting the last parity bit from its mask. On the
whole sign group $\chi(\sigma)$ is the product of the selected signs.
Fields $u_\sigma=\chi(\sigma)v_{p(\sigma)}$ form an invariant subspace
with matrix

$$
H_{pq}(\chi)=\sum_{r:\ p(r)=pq}\chi(r) B_{p,r}.
$$

The two parity classes have the same size, so no metric correction
is needed. Orthogonality of characters on each class and the dimension
count give the full decomposition into $2^{m-1}$ symmetric blocks
of order $2(m-1)$, at most ten.

## From bins to a proof

[propose.py](propose.py) proposes bins by dense numerical diagonalisation
in unrelated QR frames. It also cross-checks the non-logarithmic pair
energies by direct coordinate subtraction using the repository's
[ia.py](../../ia.py). Neither step enters the proof.

[spectrum.py](spectrum.py) uses integer interval endpoints in units of
$2^{-104}$. Repeated integer square roots and binary powering enclose
dyadic exponents. For each block, intersect transpose entries, take a
symmetric integer centre and bound the operator norm of its error by the
largest absolute row sum of the radii. Weyl's inequality bounds each
ordered eigenvalue displacement by that error.

Compute the characteristic polynomial of the centre over the integers.
To count eigenvalues above a cut, translate the variable by the cut and
count sign changes. Descartes' rule is exact here since all roots are
real (apply it also to the negated variable). Endpoint roots cause
failure. Shrink each requested bin by the error bound, round its ends
inwards to integers in the working scale and count the centre roots
inside. Matching all counts and exhausting the tangent dimension proves
the claimed enclosures. For inertia alone the analogous two cuts are
the positive and negative error bounds.

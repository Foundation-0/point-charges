# Five equal charges with exactly 18 equilibria

Ahraz Arifuddin

Place three unit charges at the cube roots of unity in the equatorial plane and two at $(0,0,\pm h)$. At **$h=28/25$** the field has exactly **18 isolated, non-degenerate zeros**, exceeding $(5-1)^2=16$. At **$h=1$** it has exactly **10**. These are counts at two fixed heights. The calculation gives no maximum over heights.

This independently checks the equal-charge phenomenon reported in [OpenPhysics-Bench, Fig. 9c](https://arxiv.org/abs/2612.18501). The repository's 24-point example uses different charge strengths.

## Orbits and signs

Use signed $x$ on the mirror $y=0$, so negative $x$ selects a bisector. Rotate by thirds of a turn and reflect in the equator. Coordinates below are rounded for display. The JSON gives exact centres and radii.

| Height | Orbit | x | z | Size | Index of the potential |
|---|---|---:|---:|---:|---:|
| 28/25 | origin | 0 | 0 | 1 | 1 |
| 28/25 | axis | 0 | 0.130047 | 2 | 2 |
| 28/25 | equatorial bisector | −0.013701 | 0 | 3 | 2 |
| 28/25 | inner vertex mirror | 0.032487 | 0.136173 | 6 | 1 |
| 28/25 | outer vertex mirror | 0.182848 | 0.272748 | 6 | 2 |
| 1 | origin | 0 | 0 | 1 | 2 |
| 1 | equatorial vertex | 0.082720 | 0 | 3 | 1 |
| 1 | vertex mirror | 0.288850 | 0.264321 | 6 | 2 |

For displacement $v$ and $d=v\cdot v$, each contribution to $H_\Phi$ is $(3vv^T-dI)d^{-5/2}$. Its trace vanishes identically. Every nonsingular Hessian therefore has index 1 or 2. The field $E=-\nabla\Phi$ has degree +1 on a large sphere and +1 on each small sphere oriented away from its charge. Subtracting the five inner degrees gives $-4$. Since $\det J_E=-\det H_\Phi$, the field contributes +1 at index 1 and −1 at index 2. Thus $N_2-N_1=4$, as observed for both $(N_1,N_2)=(7,11)$ and $(3,7)$.

At the origin the three planar forces cancel, as do the two polar forces. Reflection and rotation make the Hessian diagonal with entries $(a,a,-2a)$, where $a=3/2-2/h^3$. Scaling by $2p^3$ for $h=p/q$ gives $3p^3-4q^3$ in each planar direction. Crossing $3h^3=4$ upwards changes the origin from index 2 to index 1. For $0<z<h$,

$$
E_z(0,0,z)/z=3(1+z^2)^{-3/2}-4h/(h^2-z^2)^2.
$$

This decreases strictly to negative infinity. Its limit at zero is $3-4/h^3$, so exactly one reflected axial pair appears above the threshold.

## Why the search is exhaustive

At a zero the position is a weighted average of the sources with weights equal to inverse cubed distances. Hence it lies in their convex hull. Write $u$ for its planar component, $v_i$ for the three planar unit vertices and $t_i=u\cdot v_i$. If $W$ is the sum of all five weights and $w_i$ are the equatorial weights, taking dot products of $Wu=\sum_i w_i v_i$ gives

$$
2Wt_i=3w_i-\sum_{j=1}^3 w_j.
$$

Thus all three samples of $w(t)=(1+|u|^2+z^2-2t)^{-3/2}$ lie on one line. This function is strictly convex throughout their span, since the squared distances are positive. Two projections must coincide. The point is on the axis or in a vertical mirror. Symmetry reduces the search to $[-1/2,1]\times[0,h]$ in $(x,z)$.

The verifier bisects this rectangle along the longer side. Every leaf lies in a certified box, lies within distance $1/4$ of a pole, or excludes zero from a field component directly or by the mean value bound $E(c)+J_E(B)(B-c)$. The only sources in the rectangle are the positive vertex and upper pole. Source separations are at least 1 for these heights. Within the punctured quarter ball one field has magnitude at least 16 while the other four together have magnitude at most $4/(3/4)^2<16$. The two covers have 704 and 344 leaves respectively. No balance argument is needed to exclude missed pairs.

## Local certificates

The standard-library verifier uses fractions and integer square roots. Products and reciprocals round outwards on a grid with scale $S=10^{18}$. For each positive squared distance interval it checks square-root bounds by squaring before bounding $d^{-3/2}$ and $d^{-5/2}$.

Every box is a three-dimensional cube of radius $R=10^{-5}$. The verifier checks all pairs for strict separation in at least one coordinate. It inverts the rational midpoint of the centre Jacobian enclosure by exact row reduction to obtain $Y$. Each JSON row contains scaled upper bounds $(n,s)$ for an absolute row sum of $I-YJ_E(B)$ and the corresponding absolute component of $YE(c)$. It checks

$$
n<S,\qquad s/S+Rn/S<R/4.
$$

Consequently $x\mapsto x-YE(x)$ contracts the closed cube into its inner quarter. Its unique fixed point is a zero since $Y$ is invertible. The verifier checks that the generators take each inner cube inside a box of the same orbit. The axial and equatorial representatives are fixed by their stabilisers by uniqueness.

Symmetric Bareiss elimination on $-J_E(B)$ computes enclosing leading minors after a simultaneous row and column permutation. Each trailing entry becomes the pivot times the entry minus the corresponding cross product, divided by the preceding minor (initially 1). All three minor intervals exclude zero. Sign variations starting at +1 count negative pivots by symmetric elimination and Sylvester's law of inertia. All JSON centres, radii, distances, row bounds and minor endpoints are integers in units of $1/S$.

## Replay

Run from this directory with Python 3 and Lean 4.36.0.

```sh
sha256sum -c SHA256SUMS
python3 -I -B verify_maxwell_n5_bipyramid.py
python3 -I -O -B verify_maxwell_n5_bipyramid.py
python3 -I -B -W error verify_maxwell_n5_bipyramid.py
sha256sum -c SHA256SUMS
cd lean
lake build
lake env leanchecker --fresh MaxwellN5Bipyramid
```

Lean imports only Init. It proves the trace obstruction, counting identity, signed origin criterion, generator action, orbit distinctness and propagation under an invariant predicate. Twice the three planar projections give exact coordinates $(2x,-x+\sqrt3 y,-x-\sqrt3 y)$ on which rotation cycles entries and vertical reflection swaps the last two. The integer model uses cleared coordinates. Lean checks every row inequality, minor sign, inertia count and pairwise separation from embedded integer data. Python compares the generated data with the Lean source when present.

The analytic reduction above, interval construction, global subdivision and application of the contraction theorem remain outside Lean. The numerical search supplies only starting centres.

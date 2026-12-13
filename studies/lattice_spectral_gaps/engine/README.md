# An exactly solvable honeycomb example

Take a finite simple honeycomb torus. Put a four-dimensional spin space at
each A site and a qubit at each B site. Give the three edges at each A site
distinct labels $1,2,3$. With the first three real coordinate vectors
$e_i$ in four dimensions, set

$$
u_i=2e_i-e_1-e_2-e_3,\qquad
P_{ab}=\tfrac13 u_i u_i^T\otimes |1\rangle\langle1|_b .
$$

Here the first factor acts at A site $a$ with the incident label $i$.
This is an anisotropic projector model. Its relation to spin-3/2 AKLT is
the honeycomb incidence pattern alone. Each $u_i$ has squared norm three,
and distinct vectors have inner product $-1$. Thus each edge is a rational
orthogonal projector, adjacent edges at A fail to commute, and placing
every A site in the fourth coordinate gives a common ground state.

## Exact agreement with the local bound

In the computational basis at B, let $r$ of the three neighbouring qubits
be active (in state $|1\rangle$). The A star reduces to the sum of $r$
rank-one projectors in four dimensions. Its positive spectrum equals
that of their normalised Gram matrix $(4I_r-J_r)/3$, where $J_r$ is all
ones. For $r>0$ this gives $(4-r)/3$ once and $4/3$ with multiplicity
$r-1$. The empty sum vanishes. In particular the A star has positive
gap $1/3$ and radius $4/3$, strictly below the edge count three. The B
star consists of commuting projectors and has spectrum $0,1,2,3$.

For any two of the three edges at A, $h_{ij}=P_i+P_j$ has gap $2/3$
and radius $4/3$. Writing $H_a$ for the sum at A gives a sharp pair bound

$$
H_a^2-\tfrac13 H_a
=\sum_{i<j}\left(h_{ij}^2-\tfrac23 h_{ij}\right)\succeq0 .
$$

On the whole torus write $H_v$ for each vertex star. Every edge occurs
twice and each pair of adjacent edges occurs once. Consequently

$$
H^2-\tfrac13 H=
\sum_a(H_a^2-\tfrac13 H_a)+\sum_b(H_b^2-H_b)
+2\sum_{\{e,f\}:e\cap f=\varnothing}P_e P_f\succeq0 .
$$

Set all B sites active. One A site in the $1/3$ eigenspace and every
other A site in the fourth coordinate realise the lower bound. Exciting
all A sites to $4/3$ gives the exact radius $4|A|/3$. The upper endpoints
are attained, though the lower inequalities already give equality here.

`star.py` constructs the full 32-state star and each pair as tensor products.
It checks the spectral subspaces by rational Lagrange interpolation. Each
interpolant maps into its claimed eigenspace and the interpolants sum
to the identity, so their traces are the multiplicities. It also verifies
every conditional block. On the two-by-two torus it fixes the four B
qubits in all 16 ways and convolves the four independent A spectra within
each sector. The 4,096 states have kernel dimension 937, gap $1/3$ and
radius $16/3$.

## Independent GMP checks

From this directory run `make check` and `make bench` with a C11 compiler
supporting ASan and UBSan, POSIX clocks, GMP and Python 3.10 or later.
Both targets build in temporary files. The first compares the optimised
and sanitised binaries, tests rejection of altered rows and runs the model
in three isolated Python modes.

`check.c` reads the eight fields of each `../plane/summary.txt` row in order
as a label and $m,M,T,S,T/m,m/S,c$. It checks both ratios, their order,
and the nonnegative masses

$$
a=(MS-m)/(M-c),\qquad b=S-a,\qquad
ac+bM=m,\qquad ac^2+bM^2=T.
$$

The second moment enforces $c=(mM-T)/(MS-m)$ for these nondegenerate
inputs. Geometry and row completeness are checked separately in
`../plane/`. The C code also builds the twelve graph matrices in
`../graphs/` and the three nonempty A-star blocks directly. For each
matrix $D$ it checks the ranks and positive semidefiniteness of $D$,
$D^2-\gamma D$ and $MD-D^2$ by exact LDL elimination. A zero pivot
requires a zero residual column. These ranks certify endpoint
multiplicities, including the strict lower estimate for the 30-cycle.

The benchmark times 1,000 repetitions of one pass over the loaded rows
and all 45 matrix tests. It reports monotonic elapsed nanoseconds and
whole passes per second. On x86-64 it also counts fenced TSC ticks
(reference cycles, independent of core frequency on invariant-TSC CPUs).
Elsewhere the tick field reads zero. Linux reports process peak RSS in KiB.

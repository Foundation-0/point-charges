# Four-charge equilibria

[Four freely moving charges](MUTUAL.md) have at most one equilibrium shape
up to similarity, including reflection. A scalar monotonicity test decides
existence from the charges alone. The shape Hessian has index two and no
kernel. The argument also gives an index formula for $d+2$ charges of full
affine span in dimension $d$.

[Four fixed positive sources](MAXWELL.md) present a different question.
At a field zero with vanishing Hessian the multiplicity is eight plus the
number of projective nodes of the cubic term, and the degree of the gradient
is the number of nodes. This gives a sharp neighbourhood theorem around the
regular tetrahedron and a sign rule for asymmetric splittings. The largest
count over all four-source configurations remains undetermined here.
[Kintali](https://shivakintali.github.io/papers/Maxwell4.pdf) proved the
eleven-point lower bound. [Earlier project work](https://github.com/Foundation-0/point-charges/pull/22)
includes the flat parametrisation and the regular multiplicity calculation.

These are proposed written proofs. The numerical checks below do not
establish the universal geometric or analytic statements. No external
refereeing or exhaustive priority search is claimed.

## Reproduction

In this directory run the following with Python 3.12.

```sh
python3 -I -B verify.py
python3 -I -O -B verify.py
python3 -I -B -W error verify.py
```

The [exact checks](verify.py) reconstruct 124 rational Gram matrices, assemble
the Hessians in site coordinates, and compare their inertia and a determinant
ratio with the proof. They also check 256 fixed-source Hessians, the three
regular factorisations, the quartic identity, the splitting signs and three
truncated local algebras. For the last check the Taylor series come directly
from the four inverse square roots. Row reduction computes quotient lengths
modulo the fifth and sixth powers of the maximal ideal. Equal lengths imply
stabilisation by Nakayama's lemma. The cases have lengths 8, 10 and 11.
The occurrence of 9 follows from the three independent node differentials.

[FlatQuartic.lean](FlatQuartic.lean) proves the strict quartic estimate after
substituting the unit node equation, over a linearly ordered commutative ring.
The weights are nonnegative and the four moment equations are hypotheses.
In the proof's notation the conclusion is $40F\le-140-12S^2$ and $8F<0$.
Only this algebraic step is formalised. To reproduce with Lean 4.36.0
and a private output directory, run

```sh
build=$(mktemp -d)
lean +leanprover/lean4:v4.36.0 -j1 -o "$build/FlatQuartic.olean" FlatQuartic.lean
LEAN_PATH="$build" leanchecker +leanprover/lean4:v4.36.0 --fresh FlatQuartic
```

The theorem's printed dependencies are `propext`, `Classical.choice` and
`Quot.sound`. There are no project imports or added axioms.

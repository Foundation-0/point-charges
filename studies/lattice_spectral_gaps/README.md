# Spectral gaps from both ends of a local spectrum

For a positive operator $h$ with spectrum in $\{0\}\cup[g,M]$ and support
$G$, the product $(h-gG)(MG-h)$ is positive. Combining it with a
weighted square removes $G$ and changes the coefficients of overlapping
edge products. Whether that helps depends on the geometry.

* [Periodic lattices](plane/) gives a closed formula for every even
  square patch with two rough sides, and rational certificates for
  rectangles, honeycomb clusters and triangular patches. Two fused
  hexagons improve from $44/137$ to $468/1463$. A single hexagon
  stays at $1/2$. Separate tables state which covers need an extra
  two-edge gap.
* [Open chains](open/) treats the missing translates at both ends.
  For example, four-site windows need gap above $8/27$, with $5/17$
  sufficient on the shorter end windows.
* [Graph Laplacians](graphs/) gives an exact transfer for arbitrary
  positive weights and signed incidences. The lower bound on
  $K_{2,2,2,2}$ rises from a vacuous value to 4. A link comparison
  gives the actual gap 6. The tests reach 1,000 vertices.
* [Model and GMP checks](engine/) constructs a noncommuting honeycomb
  example with exact torus gap $1/3$. It shares the interaction graph
  of honeycomb AKLT. No AKLT gap is inferred.

Sharpness refers to the stated spaces of quadratic certificates.
The obstructions test only the specified moments. A spectral radius
below the edge count needs independent justification for projectors.

## Reproduce

From the repository root run

```sh
bash studies/lattice_spectral_gaps/check.sh
```

The suite uses Bash, standard Python 3.10 or newer, Make, a POSIX C11
compiler with address and undefined behaviour sanitisers, and GMP
headers and library. Set `PYTHON` or `CC` to choose executables.
It regenerates the data in temporary storage, runs separate exact
verifiers under `-I -B`, `-I -O -B` and `-I -B -W error`, checks
corrupted inputs and compares the optimised and sanitised C results.
The benchmark reports elapsed time, x86-64 reference ticks where
available and Linux peak resident memory. No network or accelerator is
needed. The repository workflows remain unchanged.

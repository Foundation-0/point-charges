# Split gauges for spherical energies and periodic spin gaps

Two questions have similar symmetry constraints. Can moving the two
parity classes of a cube lower its energy? Can changing the coefficients
of edge and interior projectors separately lower the local gap required
to certify a periodic chain? The calculations use distinct inequalities.
No identification of a spin Hamiltonian with a point configuration is needed.

* [Energy and derivatives](energy.md). The four-cube has $E_2=68$ at
  $t=\sqrt5-2$. For every positive exponent and for log energy this is
  the unique minimum on the curve and a saddle against unrestricted
  perturbations. The six-cube minimiser stays strictly below the
  corner balance for every finite exponent.
* [Full second variation](spectrum.md). The four-cube saddle has six
  negative directions at each of the five tested potentials. The
  six-cube loses nine negative directions along its stationary branch
  between $s=369047/65536$ and $s=369048/65536$.
* [Periodic threshold](corrected.md). Retaining the upper spectral endpoint
  in each window improves the sufficient local gap from $k/A$ to
  $(k-1/k)/(A-1)$ for $k=n-1>2$ and $A=n(n^2-1)/6$.
  [Matching duals](kernels.md) prove sharpness within two classes of
  quadratic certificates.
* [Physical projectors](spin.md). Allowing individual pair coefficients
  gives periodic gaps of at least $43/125$ for AKLT ($N\ge9$) and
  $13/125$ for Majumdar–Ghosh (even $N\ge12$). A three-vector dual
  excludes all positive six-site bounds for the latter in the stated class.

## Replay

With Python 3.12, Bash, a C11 compiler supporting ASan and UBSan,
and the GMP development headers and library, run from the repository root

```sh
bash studies/split_gauge/check.sh
```

This compares the optimised and sanitised C searches with [search.txt](search.txt),
regenerates [energy.tsv](energy.tsv), verifies [spectrum.tsv](spectrum.tsv)
and checks the spin certificates and negative controls. The exact Python
checks use the standard library alone and run in three isolated modes.
The C search and Python verifiers share only the text transcript.

For an optional independent numerical proposal using NumPy, run

```sh
python3 -I -B studies/split_gauge/propose.py > /tmp/spectrum.tsv
python3 -I -B studies/split_gauge/spectrum.py /tmp/spectrum.tsv
```

Rounding near a bin edge may change a proposed centre. The integer
verifier decides whether the proposed enclosure is valid.

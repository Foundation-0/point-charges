# Three positive charges: the simple-caustic proof, and exact counts in space

For three positive Coulomb charges at noncollinear sites the plane has at most four equilibria, and the sharp
bound is four (improving the historical bound of six), because the minimum set is a disk whose charge image is a simple
caustic with exactly three ordinary cusps. The full proof is in
[REPORT.md](REPORT.md).

What is covered:

- **Planar proof.** The set where the Hessian has positive determinant is a strictly convex disk, its charge image
  is an embedded curve with exactly three ordinary cusps and no inflections, and the maximum number of equilibria is four.
- **Interval certificates.** Isosceles triangles at 259 rational heights, plus a uniform certificate for the flat and
  tall tails, isolate all three contacts. A separate interval cover gives the turning bounds on the whole boundary.
- **Regular tetrahedron with strengths (1,1,1,q).** Exactly 5, 1 and 3 equilibria for q below, at and above 1.
- **Five-charge mirror covers.** Exactly 24, 24 and 18 equilibria for the ABK strengths, a rational strength at the
  same height, and five equal charges at height 28/25. All exceed the Maxwell bound 16.

Scope: the three-dimensional counts are for the specified configurations only. No global maximum over bipyramids,
and no bound for four or five arbitrary sites, follows. Section 9 of the report lists what stays open.

## Check it yourself

```
python3 -I -B studies/maxwell-three-charge-simple-caustic/verify_maxwell_simple_caustic_and_3d.py
```

The verifier uses only the Python standard library, exact rationals and interval arithmetic. It also runs under
`-I -O -B` and `-I -B -W error` with byte-identical output, and rejects 8 deliberately corrupted checks. The expected
output digest is in Section 10 of the report.

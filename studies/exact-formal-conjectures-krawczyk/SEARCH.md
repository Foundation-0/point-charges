# Approaching the collinear locus

With three **integer** sites, the search routine returns
`0x1.ffffffffffffep-1`, or $1-2^{-52}$, for $|D|^2$. All the coordinates
fit in 53 bits. The error enters after the sites have been read exactly.

Take $a=158563$, $b=158564$ and put the sites at

$$
((a^2-1)b,0,0),\quad ((b^2-1)a,0,0),\quad (0,2ab,0).
$$

Their distances are $(a^2+1)b$, $(b^2+1)a$ and $(b-a)(ab+1)$.
The exact determinant gives

$$
|D|^2 =
\left(1+\frac{a(b-a)}{(a^2+1)(b^2+1)}\right)^2
=\left(\frac{632139449720469720653}{632139449720469562090}\right)^2 > 1.
$$

The excess is a little over two binary64 units in the last place at one.
Subtracting one cancels the leading digits of the score, exposing the
roundoff accumulated in the determinant and its normalisation.
Both [C](as_search.c) and [Python](as_replay.py)
reproduce the same false violation. [The rational calculation](atiyah.py)
uses the coordinates directly.

## What each start measures

For each displacement $(x,y,z)$ of length $r$, choose the coefficients $(u,v)$
of the factor $uX+vY$ as $((x+iy)/(r-z),-1)$ when $z\le0$ and
$(1,(-x+iy)/(r+z))$ otherwise. The reverse factor has coefficients
$(\bar v,-\bar u)$. In the convention of
[Mazur and Petrenko, §1](https://arxiv.org/pdf/1102.4662#page=2),
normalising both factors divides their joint contribution to the determinant by
$|u|^2+|v|^2$. The score divides the squared modulus of the raw determinant
by the square of the product of these pair norms. Elimination uses partial
pivoting. A coincident pair rules out a proposal.

Starts cycle through 13 cases. Ten perturb a triangle, a regular tetrahedron,
a triangular bipyramid, a square pyramid, a line or a nearly planar cluster
with a close pair. Each start alternates eight random single-coordinate moves
with eight moves contracting transverse distances to the first edge by a factor
of $3/8$. It accepts only strict decreases. This favours nearly collinear
configurations by design. A winning score carries no stationarity guarantee.

The other three cases use $n-1$ points $((t-1/t)/2,0,0)$ and one point
$(0,1,0)$. Each off-axis distance is $(t+1/t)/2$. All parameters remain
positive integers as the search alternates doubling with a random low bit and
moving one parameter up or down by $\lfloor t/8\rfloor$. The scaled example
above belongs to this family. The 1,000-start replay selects the following
parameters by binary64 score, then the proof code evaluates those sites exactly.

| $n$ | Start (from zero) | Parameters in site order |
|---|---:|---|
| 3 | 244 | 7012, 6980 |
| 4 | 284 | 9691, 10593, 22105 |
| 5 | 974 | 8254, 9145, 24883, 31288 |

## Replay

From this directory, run

```sh
work=$(mktemp -d)
gcc -std=c11 -O3 -Wall -Wextra -Werror -ffp-contract=off as_search.c -lm -o "$work/as_search"
"$work/as_search" 1000
python3 -I -B as_replay.py 1000
time "$work/as_search" 500000
```

The checksum folds in the binary64 bits of **every** final score in start
order. The replay prints the best start per case, accepted moves, score and
either the fan parameters or the binary64 words of each $(x,y,z)$ triple in
site order. Those words identify dyadic rational coordinates exactly.

Each 500,000-start run includes 8,500,000 search evaluations.
Timings depend on the machine and stay out of the replay comparison.

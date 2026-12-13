# Open chains with a smaller required end gap

Let $H=\sum_{i=1}^{m}P_i$ on $N=m+1$ sites, with $P_i$ orthogonal
projectors and $[P_i,P_j]=0$ for $|i-j|>1$. The terms may vary.
Assume a common zero-energy vector. For $k=n-1\le m$, test all runs
of $k$ bonds and both end runs of each shorter length. A local gap
$g$ means the positive spectrum lies in $[g,s]$ for a run of $s$ bonds.
One can always cap the gap lower bound at one.

The following thresholds are sharp for a **size-independent positive
bound in the indicated classes of squares**. The first three comparison
columns use the minimum over all tested gaps. In the last two threshold
columns, only the full runs need gap **strictly above** $\tau$. The
shorter runs need gap **at least** $e$. Using the same gap everywhere
is also valid. The last column uses this common-gap version.

| $n$ | uniform | $10^4 G_{\rm LM}$ interval | weighted | corrected $\tau$ | sufficient end $e$ | guaranteed global gap at weighted threshold |
|---|---|---|---|---|---|---|
|4|1/3| (3245,3246) |3/10|8/27|5/17|1/196|
|5|1/4| (2360,2361) |1/5|15/76|7/36|1/321|
|6|1/5| (1832,1833) |1/7|12/85|5/36|1/546|
|7|1/6| (1483,1484) |3/28|7/66|2/19|5/4466|

For translation-invariant chains without extra boundary terms, these
tests use the local sizes in [Lemm–Mozgunov, Theorem 2.5 and
Remark 2.6(ii–iii)](https://arxiv.org/pdf/1801.08915#page=10) when
$N\ge2n$. Their refined threshold simplifies to
$G_{\rm LM}=2/(k+\sqrt{k^2+\binom{k}{3}})$. The verifier compares by
squaring positive quantities. Their weighted **average** edge test in
Theorem 2.7 has different hypotheses. The uniform and weighted thresholds
coincide numerically with the
[Knabe and Gosset–Mozgunov periodic tests](https://arxiv.org/pdf/1512.00088#page=5).
Open chains require control at the ends. No priority claim is intended.

## Certificate classes

Each class admits global squares of real linear combinations of the
$P_i$ and nonnegative multiples of disjoint products. On each tested
run let $h$ be its sum, $G$ its support projection and $W$ any weighted
sum of its projectors. Every term annihilates $\ker h$, so $GP_i=P_iG=P_i$
within that run.

* The uniform class adds $(c h-bG)^2$ and nonnegative multiples of $h-gG$.
* The weighted class allows $(W-bG)^2$ with arbitrary real coefficients.
* The corrected class further allows $uG+vh+qh^2$ whenever
  $u+vz+qz^2\ge0$ throughout $[g,s]$.

Weights may vary by run and square. The dual below uses only the indicated
degree-two relations, including idempotence and commutation of disjoint
terms. The single inequality $h(sI-h)\succeq0$ already follows from
$\sum_{i<j}(P_i-P_j)^2$ on the run. The gain uses joint positivity at
both endpoints on the support.

## Clipping the windows

Use every integer start $2-k,\ldots,m$ for a length-$k$ window on
bonds $1,\ldots,m$. Clip it to the chain and retain the corresponding
entries of the position profile $w$. Thus its leftmost and rightmost
truncations generally have different weights. The local contribution is

$$
(W-bG)^2 + a(h-gG)(sG-h) + r(h-gG)
= W^2-ah^2-2bW+(b^2/g+ag)h,
\qquad r=b^2/g-as.
$$

Require $a,r\ge0$. The square has rational rank-one Gram vector
$(w_{\rm clipped},-b)$. For $X=h-gG$ and $Y=sG-h$ the product is
$(XYX+YXY)/(s-g)$ when $g<s$ and zero otherwise. This gives the
positive multipliers explicitly.

First take a common $g$, $b=1$ and $a=0$ except in the corrected class,
where $a=1/(kg)$. Use $w_j=k$ for the uniform class and $w_j=j(n-j)$
otherwise. With $A=k(k+1)(k+2)/6$ the thresholds and slopes are

| class | threshold $t$ | slope $d$ |
|---|---|---|
|uniform|$1/k$|$k$|
|weighted|$k/A$|$k$|
|corrected|$(k-1/k)/(A-1)$|$k-1/k$|

Write $C_p=\sum_{j=1}^{k-p}w_jw_{j+p}$ and
$\beta=C_1-(k-1)a$. Every pair at separation $p<k$ occurs in
exactly $k-p$ positions, even next to an end. Its ordered coefficient
is $C_p-(k-p)a$ for $p>0$, zero beyond the window. For $p\ge2$ this
is strictly below $\beta$, since $C_1-C_p\ge (p-1)k^2$ for
$p\le k$ and $a<k^2$ in the stated ranges. To see the correlation
estimate, expand the symmetric unimodal profile into nonnegative
multiples of centred interval indicators. The full interval has
coefficient $k$, and all interval overlaps decrease weakly under a
shift away from the common centre. In particular $\beta>0$.
Fill each deficit with a nonnegative multiple of
$P_iP_j=(P_iP_j)^*(P_iP_j)$.

The diagonal coefficient equals
$C_0-ka-2\sum_j w_j+k(1/g+ag)$.
Subtracting it from $\beta$ gives $d(1/t-1/g)$, since
$C_0-C_1=k^2$ for constant weights and $A$ for the quadratic profile.
In the latter case $w_j-(w_{j-1}+w_{j+1})/2=1$ with zero exterior
values. Thus $H^2\succeq d(1/t-1/g)H/\beta$ and the same coefficient
bounds the positive spectrum from below.

## Lowering the end requirement

Keep the corrected full windows at gap $g\in[\tau,1]$. Keep
$a=1/(kg)$ everywhere, discard both singleton windows and use local
gap $e$ and the following $b_s$ on the shorter runs, in increasing
order $s=2,\ldots,k-1$.

| $n$ | $b_s$ |
|---|---|
|4|24/25|
|5|17/20, 24/25|
|6|77/100, 23/25, 97/100|
|7|89/100, 47/50, 97/100, 49/50|

Only diagonal terms change. This gives the global bound
$(1-1/k)(1/\tau-1/g)/\beta$. The verifier expands both ends
simultaneously for $k\le m\le 2k+1$ and checks the diagonal deficits
against this bound after multiplication by $\beta$. Fill them with
$P_i^2$. For larger $m$, the first and last $k-1$ diagonal positions
are unchanged and all other positions have the common full-window
coefficient. Every off-diagonal case has already appeared. All
deficits and multiplier tests are affine in $1/g$, so the two endpoint
checks cover the entire range. The values of $e$ are sufficient,
without any claim that they are minimal.

## Dual obstruction and ranks

For **every** finite $m$, set $\ell(P_i)=1$ and
$\ell(P_iP_j)=(B_m)_{ij}$ with diagonal one, nearest off-diagonals
$-1/2$ and other entries zero. This path matrix is positive definite,
as half the Dirichlet path Laplacian. Then $\ell(H^2)=1$ and
$\ell(H)=m$. For each length $s\le k$ the moments of $h,h^2$
are $s,1$.

* Uniform squares have a rank-one moment matrix for $(h,G)$, the
  outer product of $(1,s)$ with itself. The gap term has value
  $s-gs^2\ge0$ at $g=1/k$.
* For weighted and corrected squares set $\ell(G)=S_s=s(s+1)(s+2)/6$.
  The moment matrix for $(P_1,\ldots,P_s,G)$ in local coordinates is
  $M_s=\left(\begin{smallmatrix}B_s&\mathbf1\\\mathbf1^T&S_s\end{smallmatrix}\right)$.
  Its LDL factors have pivots $(i+1)/(2i)$ for $1\le i\le s$, then zero,
  subdiagonal $-i/(i+1)$ within the path and final row $(1,2,\ldots,s,1)$
  in the unit lower factor. Thus its rank is $s$ and the Schur defect
  $B_s-\mathbf1\mathbf1^T/S_s$ has rank $s-1$. At the weighted threshold
  $s-gS_s\ge0$ for all $s$.
* In the corrected class the moments $(S_s,s,1)$ are represented for
  $s\ge2$ by masses $(sS_s-s)/(s-c_s)$ at
  $c_s=(s^2-1)/(s(S_s-1))$ and the remaining mass at $s$. For a singleton
  take unit mass at one. All masses are nonnegative and all atoms at
  least $\tau$, also covering the relaxed end condition.

At or below the respective threshold, any certificate
$H^2-\alpha H$ therefore has $\alpha\le1/m$. This excludes a
positive bound uniform in size. It does not exclude a positive
bound for an individual length.

The ranks above for full windows are **forced in the limiting averaged
dual**. Indeed take any sequence of real symmetric duals with
$\ell(H)=1$ and $\ell(H^2)\to0$ at the threshold. All disjoint moments
are nonnegative. Their sum tends to zero by the strictly positive
disjoint deficits in the primal certificate, bounded below independently
of $m$. Hence the sum of nearest-neighbour moments tends to $-1/2$.
Summing the window matrices over all starts with zero padding gives
projector block tending to $B_k$ and support column of ones, since
each bond occurs once in each position. In the uniform class use only
the aggregated $h$ row, giving moments $k,1$. Vanishing of the summed
square forces the final support entry to $k^2$ or $A$ respectively.
For the relaxed version the strict diagonal deficits at both ends force
the first and last $k-1$ bond moments to vanish in the limit. One can
therefore sum just the full windows, with the same limiting block by
Cauchy–Schwarz. This fixes the rank-one uniform block and the rank
$k$ weighted and corrected blocks, including their rank $k-1$ Schur
defects. These are formal quadratic duals, with no assertion of a
physical realisation or finite-length rank minimality.

## Reproduction

Run in this directory. The generator eliminates a tridiagonal system
and searches rational end multipliers. The independent verifier rebuilds
the Gram factors, expands every ordered pair, checks scalar moments and
rejects six corruptions.

```sh
python3 -I -B search.py | diff -u witness.json -
python3 -I -B verify.py
```

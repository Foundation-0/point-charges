# A smaller sufficient local gap from a second spectral endpoint

Let $H=\sum_i P_i$ on a frustration-free ring of $N\ge 2n$ sites with
nearest-neighbour orthogonal projectors. More generally it suffices that
terms at cyclic distance at least two commute. Write $k=n-1\ge2$ and assume
every sum $h$ of $k$ consecutive terms has spectrum in $\{0\}\cup[\gamma,k]$.
The projectors may vary around the ring. Put

$$
w_j=j(n-j),\quad A=\sum_{j=1}^k w_j=\frac{n(n^2-1)}{6},\qquad
C_d=\sum_{j=1}^{k-d} w_j w_{j+d}.
$$

**Claim.** If $\gamma>\tau_n=(k-1/k)/(A-1)$, the periodic gap is at least

$$
\frac{A-1-(k-1/k)/\gamma}{C_1-(k-1)/(k\gamma)}.
$$

| sites $n$ | Knabe | Gosset–Mozgunov | $\tau_n$ | guaranteed gap at $\gamma=6/[n(n+1)]$ |
|---|---|---|---|---|
| 3 | 1/2 | 1/2 | 1/2 | 0 |
| 4 | 1/3 | 3/10 | 8/27 | 1/196 |
| 5 | 1/4 | 1/5 | 15/76 | 1/321 |
| 6 | 1/5 | 1/7 | 12/85 | 1/546 |
| 7 | 1/6 | 3/28 | 7/66 | 5/4466 |

Since $A>k^2$ for $k>2$, this strictly lowers the
[Gosset–Mozgunov threshold](https://arxiv.org/abs/1512.00088) $k/A$
for every $n>3$. The leading asymptotic constant remains six.
This comparison concerns sufficient local gaps. For example the
[Hughes four-site preprint](https://hexagonmath.org/pdf/2612.00535v2)
gives the still smaller four-site threshold $1-1/\sqrt2$ with a
different local multiplier. We make no claim of optimality among general
operator inequalities or of priority. The proof here concerns periodic
global chains with open test windows. [Open global boundaries](https://arxiv.org/abs/1801.08915)
require separate edge estimates.

## Proof

On a window let $G$ project onto the support of $h$ and $W=\sum_jw_jP_j$.
All terms annihilate $\ker h$ by positivity, so $P_jG=GP_j=P_j$.
For $a=1/(k\gamma)$ expand

$$
0\preceq (W-G)^2 + a(h-\gamma G)(kG-h)
= W^2-ah^2-2W+a(k+\gamma)h.
$$

The second term is positive by functional calculus. For $\gamma<k$ it
also has a certificate using only the two commuting positive factors
$X=h-\gamma G$, $Y=kG-h$ since
$XY=(XYX+YXY)/(k-\gamma)$. At $\gamma=k$ the product vanishes.
This step retains the negative quadratic term in the upper bound
$G\preceq (1/\gamma+1/k)h-ah^2$. Using only $G\preceq h/\gamma$
would give the ordinary weighted-square test.

Sum over translates. In $\sum(W^2-ah^2)$ the diagonal coefficient is
$C_0-ka$ and the separation-$d$ anticommutator coefficient is
$C_d-(k-d)a$ for $1\le d<k$, zero beyond. Each overlapping pair must
match $\beta=C_1-(k-1)a$ exactly. Since $N\ge2n$, no pair occurs in both
orientations of a short arc. Disjoint anticommutators equal
$2(P_iP_j)^*(P_iP_j)$ and can be added with nonnegative coefficients.

To check these signs, write $w$ as $k$ times the indicator of the full
window plus a nonnegative combination of indicators of nested centred
intervals. The overlap of any two such intervals decreases weakly as
their centres separate. Thus $C_1-C_d\ge k^2(d-1)$ for $1\le d\le k$,
including $C_k=0$. Since $a\le (A-1)/(k^2-1)<k^2$, all required
remainders are nonnegative and $\beta>0$.
Finally $C_0-C_1=A$ follows by multiplying
$w_j-(w_{j-1}+w_{j+1})/2=1$ by $w_j$ with zero endpoints and summing.
The expansion now gives

$$
\beta H^2\succeq [2A-ak(k+\gamma)-(C_0-C_1)+a]H,
$$

as claimed. Diagonalising $H$ proves the gap estimate.

## Certificate

[corrected.py](corrected.py) expands the ordered words with the C search's
primitive integral weights and multiplier $b$ (the common scaling of
$W$ and $G$). It checks the entire interval in $1/\gamma$ by affine
interpolation between the two endpoints. [kernels.md](kernels.md) gives
the dual obstruction within each specified class of squares. In
particular the original obstruction cannot rule out the correction above.

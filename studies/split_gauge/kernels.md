# Exact gap tradeoffs for two classes of local squares

Use the periodic chain, window of $k=n-1$ projectors, local Hamiltonian
$h$, support $G$ and global Hamiltonian $H$ of [the threshold proof](corrected.md).
Fix a desired global lower bound $0\le\alpha\le1$.
The two certificate classes below give different sharp requirements on
the common local gap $\gamma$. The distinction matters even at fixed $n$.

Both allow sums of arbitrary squares $(W-bG)^2$ on each window, where
$W=\sum_j w_j P_j$ and the coefficients are real. The weights may be
signed, asymmetric and different in every square. Both allow squares of
arbitrary real linear combinations of the global projectors and
nonnegative multiples of disjoint products. Expand with
$P_i^2=P_i$, $P_iG=GP_i=P_i$ inside a window, $G^2=G$ and commutation
at distance at least two. The allowed local spectral terms distinguish
the two classes.

* The **ordinary** class adds nonnegative multiples of $h-\gamma G$.
* The **corrected** class allows any $uG+vh+qh^2$ whose scalar polynomial
  $u+vt+qt^2$ is nonnegative on $[\gamma,k]$.

A certificate writes $H^2-\alpha H$ as a sum of the indicated terms.
Thus the classes include arbitrary positive semidefinite mixtures of
window weights. Additional relations between projectors, or products
with other local multipliers, can change the answer.

## Sharp requirements

Let $B$ be the $k$-by-$k$ tridiagonal matrix with diagonal one and
off-diagonal $-(1-\alpha)/2$. Put $x=B^{-1}\mathbf1$,
$S=\sum_j x_j$ and $T=\mathbf1^T B\mathbf1=1+\alpha(k-1)$.
The least sufficient local gaps in these classes are

$$
\gamma_{\rm ord}=k/S,\qquad
\gamma_{\rm corr}=\frac{k^2-T}{k(S-1)}.
$$

At $\alpha=0$ these are the infima for a strictly positive bound.
Here $x_j=j(n-j)$, recovering the
[Gosset–Mozgunov](https://arxiv.org/pdf/1512.00088) threshold
$6/[n(n+1)]$ and the smaller [corrected threshold](corrected.md).
Restricting the ordinary class to a uniform window weight in the
translated construction gives $1/k$ since $C_0-C_1=1$ and $\sum w_j=k$.

For a global bound of $1/3$ the optimal weights change.

| $n$ | primitive profile proportional to $x$ | ordinary | corrected |
|---|---|---|---|
| 3 | 1, 1 | 2/3 | 2/3 |
| 4 | 4, 5, 4 | 7/13 | 77/144 |
| 5 | 3, 4, 4, 3 | 10/21 | 35/74 |
| 6 | 11, 15, 16, 15, 11 | 15/34 | 68/155 |
| 7 | 8, 11, 12, 12, 11, 8 | 13/31 | 650/1557 |

The [six-site AKLT certificate](spin.md) also improves on the
**optimal corrected transfer using just the six-site gap**. For
$\alpha=3/10$ one has $x=(491,680,729,680,491)/253$. This requires
$\gamma_{\rm corr}=14421/35225$, above the verified open gap upper
endpoint $797/2000$. The direct lower bound $43/125$ therefore gains
more than $11/250$ over any such generic transfer.

### Construction

$B$ is a convex combination of the identity and half the path
Laplacian with zero boundary values, hence positive definite.
Its inverse is nonnegative by the geometric series for $I-B$,
so $x_j\ge1$. Symmetry gives $x_j=x_{k+1-j}$. At a maximum the
equation $Bx=\mathbf1$ gives $\alpha\max x_j\le1$. With zero
endpoints the second differences are therefore nonpositive, since

$$
(1-\alpha)(x_{j-1}-2x_j+x_{j+1})=2(\alpha x_j-1).
$$

For $\alpha=1$ the profile is constant. In all cases $x_j\le j x_1$.

Use $w=x$ and $b=1$. Add either $h/\gamma-G$ to the local square
or the spectral term $(h-\gamma G)(kG-h)/(k\gamma)$.
After summing translates, the separation-$d$ coefficient at $1\le d<k$
is $C_d-(k-d)a$ where $C_d=\sum_j x_jx_{j+d}$ with zero extension.
Here $a=0$ in the ordinary case and $a=1/(k\gamma)$ in the corrected
case. Put $\beta=C_1-(k-1)a$. Subtracting $(1-\alpha)\beta$ from
the linear coefficient gives, using $x^T B x=S$,

$$
-S+k/\gamma \quad\text{or}\quad -S+1+(k^2-T)/(k\gamma),
$$

respectively. These vanish at the stated thresholds.

For $1<d\le k$, $C_1-C_d\ge(d-1)x_1^2$ by expanding $x$ in centred
interval indicators as in [the threshold proof](corrected.md).
At the corrected threshold $a=(S-1)/(k^2-T)<x_1^2$. Indeed
$S\le k(k+1)x_1/2\le k(k-1)x_1$ for $k\ge3$ and $T\le k$.
For $k=2$ use $S=2x_1$ and $2x_1-1<2x_1^2$.
Consequently $\beta>0$ and **every** disjoint pair has strictly positive
residual coefficient. Adding those products and dividing by $\beta$
gives the desired certificate. Continuity in $\alpha$ gives a positive
bound above the zero-target threshold.

### Dual and minimality

Define a real cyclic degree-two functional on projector words. Set
$\ell(P_i)=1$, $\ell(P_iP_j)=D_{ij}$, with $D$ the cyclic version of
$B$ on all $N$ terms, and $\ell(G)=S$ in every window. The cyclic
matrix is positive semidefinite since it is a convex combination of
the identity and half the cycle Laplacian. Its rank is $N-1$ for
$\alpha=0$ and $N$ otherwise. The window moments for $(G,P_1,\ldots,P_k)$
are

$$
M=\begin{pmatrix} S & \mathbf1^T \\ \mathbf1 & B \end{pmatrix}\succeq0,
\qquad \mathrm{rank}\, M=k.
$$

Indeed $S=\mathbf1^TB^{-1}\mathbf1$. The Schur complement
$B-\mathbf1\mathbf1^T/S$ is positive semidefinite of rank $k-1$
with null vector $x$. Thus every allowed square has nonnegative
evaluation, and disjoint products have zero evaluation.

At the ordinary threshold $\ell(h-\gamma G)=k-\gamma S=0$.
At the corrected threshold the three moments
$(\ell(G),\ell(h),\ell(h^2))=(S,k,T)$ are represented by positive or
zero masses $p=k(S-1)/(k-\gamma)$ at $\gamma$ and $S-p$ at $k$.
Indeed $ST\ge k^2$ by Cauchy–Schwarz, so $k\gamma\le T$ and
$\gamma S\le k$. Substitution gives the stated moments. This proves
nonnegativity on **all** allowed spectral terms, also for any weaker
local gap assumption.

Finally $\ell(H^2-\alpha' H)=N(\alpha-\alpha')$, excluding every
$\alpha'>\alpha$. For a local gap strictly below either threshold
at $\alpha>0$, continuity gives the same exclusion with a slightly
smaller target. This proves sharpness.

For $0\le\alpha<1$ the real symmetric dual is forced at equality, even
without translation invariance. Normalise $\ell(H)=N$ and write
$d_i=\ell(P_i)$ and $r_i=\ell(P_iP_{i+1})$. All disjoint moments vanish
by the strict residuals. Every translated window square in the
construction has zero evaluation, so each positive semidefinite window
matrix annihilates $(-1,x)$. Taking the rows for $P_i$ when it is the
first and last term of the window gives

$$
r_i=r_{i-1}=-(x_1-1)d_i/x_2=-(1-\alpha)d_i/2.
$$

Thus $d_i=1$ throughout the ring. The support row now forces
$\ell(G)=S$. At $\alpha=1$ the same conclusions hold among
translation-invariant duals. This proves minimality of the displayed
ranks in those classes. This separating functional only tests the
specified quadratic certificates. It need not extend to moments of
arbitrary words in a physical chain.

## Reproduction

[search.c](search.c) enumerates $\sum_{k=2}^6 16^k=17{,}895{,}680$
ordered generic profiles. For both targets it minimises
$w^TBw/(\sum w_j)^2$. The corrected optimum has the same direction.
The physical search uses a coarse grid in the first free
coefficient and also the outer diagonal for four-term windows.
It bisects the central diagonal, then refines individual coordinates
at steps 16 down to 1 in units of $1/1000$. For the longer windows
the other coordinates start from the explicit seeds in the source.
For zero magnetisation the C code further separates even and odd
spin-flip parity. GMP fraction-free elimination decides feasibility. The physical
search makes no claim of grid optimality.

[kernels.py](kernels.py) independently expands the translated ordinary
squares on the shortest ring used here, reconstructs rational LDL
factorisations, and verifies the dual, corrected coefficients and
endpoint masses for both targets. [corrected.py](corrected.py) checks
the separately printed scaled correction and [spin.py](spin.py)
verifies the physical records. Run from this directory with GMP headers
and the GMP library installed.

```sh
cc -std=c11 -O3 -Wall -Wextra -Werror search.c -lgmp -o /tmp/split-search
/tmp/split-search | diff -u search.txt -
python3 -I -B kernels.py
python3 -I -B corrected.py
python3 -I -B spin.py
```

# How close to equality is the refined BMV bound?

At the best positive definite sample from 240,000 trials, one common eigenvector already accounts for almost the entire trace. The other two coordinates carry the noncommutativity. This makes it possible to bound the ratio in the question itself even as one eigenvalue tends to zero.

## The two comparisons

For $m=n+k$, write $c_k=[x^k]\operatorname{tr}(A+xB)^m$ and $p=c_k/\binom{m}{k}$. Daniel Hägele's [Problem 40, equation (1)](https://oqp.iqoqi.oeaw.ac.at/refinement-of-the-bessis-moussa-villani-conjecture) asks in particular whether

$$E=\operatorname{tr}\exp(n\log A+k\log B)\ \le\ p.$$

The [pinned lower statement](https://github.com/google-deepmind/formal-conjectures/blob/fcc65ae968f10a4a6309eeb2197d2f566f4d41c4/FormalConjectures/OpenQuantumProblems/40.lean#L107-L120) requires positive definite matrices. We use $E$ only there. The polynomial comparisons extend to the positive semidefinite boundary. The checker also verifies $c_j\ge0$ for every $j$ on each retained input, the [Lieb–Seiringer coefficient formulation](https://doi.org/10.1023/B:JOSS.0000019811.15510.27) of [Stahl's theorem](https://doi.org/10.1007/s11511-013-0104-z). The proposed *upper* bound by $\operatorname{tr}(A^nB^k)$ has [counterexamples](https://arxiv.org/abs/2603.19927).

Take $n\ge k\ge1$, $q=\max(2,k)$, $A=U^q$ and $B=V^{q/k}$. Then

$$E\le T=\operatorname{tr}((U^nV)^q).$$

This follows from [Hägele, equations (1) and (E), Lemma 2](https://arxiv.org/pdf/2611.00129#page=3) by taking $r=1/q$ in the Araki–Lieb–Thirring comparison with the Lie–Trotter limit. For $k=1$ we always have $p=\operatorname{tr}(A^nB)$ by cyclicity. Choosing $q=2$ avoids forcing $T=p$. Thus $p/T$ is a computable lower bound for $p/E$. A value below one would require checking $E$ itself. Hägele's Theorem 1 already covers $d\le2$, $k\le2$, and $d=3$ through degree seven.

## Integer search and independent checks

Each trial chooses $U$ diagonal with entries in $\{1,2,3,4\}$ and $V=GG^*+sI$ with $G$ a real or Gaussian integer $d\times(d-1)$ matrix. The construction forces $U_{11}\ne U_{22}$ and $V_{12}\ne0$. With $s=0$ the second letter is singular, with $s=1$ both letters are positive definite. The 240 strata cover both shifts, both entry types, $d=2,\dots,5$, $m=3,\dots,8$ and every mixed split up to interchanging the letters. Pure powers give equality.

`bmv.c` sums words by prefixing either letter and compares ratios by Euclidean division. A trial number fixes the pseudorandom state and stratum. `bmv_replay.py` independently sums by total degree, ranks with fractions and includes every score in the checksum. `bmv.py` checks the retained matrices by all principal minors using Gaussian Bareiss elimination. It evaluates the trace polynomial at $0,\dots,m$ and recovers all coefficients by Newton interpolation. Claims about the search minimum require replaying the scan. A list of winners alone suffices to verify the inequalities on those examples.

The absolute row sums of $V$ are at most 41 by the construction of $G$. The maximum column sum of the entrywise absolute values of $G$ times the maximum row sum is at most $2d(d-1)$ for $d\ge3$ and at most 8 for $d=2$. Since $nq\le16$ and $q\le4$, the sum of absolute path weights even for a whole coefficient trace is bounded by $5\cdot70\cdot4^{16}\cdot41^4<2^{63}$. This bounds intermediate real and imaginary multiply-adds too. Only the generator and checksum use unsigned modular arithmetic.

| Trials | Shift | Trial | $(d,n,k)$ | $c_k$ | $T$ | Smallest sampled $p/T$ |
|---:|---:|---:|---|---:|---:|---:|
| 2,400 | 0 | 1585 | (3,5,2) | 22051176 | 1049665 | 61768/61745 |
| 2,400 | 1 | 1609 | (3,4,3) | 4699160844 | 134252136 | 55942391/55938390 |
| 240,000 | 0 | 20389 | (3,4,4) | 4810381154690 | 68719560257 | 481038115469/481036921799 |
| 240,000 | 1 | 62397 | (3,4,4) | 24352586397460 | 347893469968 | 1217629319873/1217627144888 |

From this directory, the longer run is reproducible with

```sh
work=$(mktemp -d)
gcc -std=c11 -O3 -Wall -Wextra -Werror bmv.c -o "$work/bmv"
"$work/bmv" 240000 > "$work/c"
python3 -I -B bmv_replay.py 240000 > "$work/py"
cmp "$work/c" "$work/py"
python3 -I -B bmv.py "$work/c"
```

## Direct enclosures of the logarithmic ratio

On the positive definite half of each scan the smallest sampled $p/E$ lies in one of the following intervals. The numerator and denominator have different roles. The code recovers $p$ by exact interpolation and encloses $E$ with [matrix series](log_exp.py).

| Total trials | Positive definite trials | Minimising trial | Enclosure of $10^{14}p/E$ |
|---:|---:|---:|---:|
| 2,400 | 1,200 | 1609 | [100011065274868,100011065274869] |
| 240,000 | 120,000 | 62397 | [100000242377194,100000242377195] |

For each of $X=U,V$, positivity of $X-I$ in the semidefinite sense and $\operatorname{tr}(X-I)\le40$ put the spectrum in $[1,41]$. Hence $Y=I-8(X+4I)^{-1}$ has norm at most $r=5/6$. The resolvent comes from exact cofactors. The spectral theorem gives

$$\log(X/4)=2\sum_{j=0}^{127}\frac{Y^{2j+1}}{2j+1}+R,\qquad
\|R\|\le\frac{2r^{257}}{257(1-r^2)}.$$

Set $H=nq\log(U/4)+q\log(V/4)$. Since $|\log(x/4)|<3$ on this spectrum and $q(n+1)\le20$, we have $\|H/64\|<1$. Evaluate the exponential on $H/64$ through degree 36, enclose the tail by $2/37!$ and square six times. Each norm error bounds each real and imaginary entry error. Restoring the scalar shifts gives $E=4^{q(n+1)}\operatorname{tr}\exp H$. All interval operations round outwards to multiples of $2^{-128}$.

To rank all positive definite trials, first enclose $p/E$ for the 120 winners selected by $p/T$. Let $b$ be the smallest upper endpoint. A stratum whose minimum $p/T$ exceeds $b$ cannot improve the answer because $p/E\ge p/T$. In the remaining strata the code recomputes every score and evaluates the series for any additional trial with $p/T\le b$. Both replays have zero additional contenders. Thus the intervals in the table concern the full finite scans, conditional on replaying the stratum minima. Neither search gives a lower bound on the infimum over arbitrary noncommuting pairs.

## Continuous boxes

At each of the 240 retained centres of either scan, $p-T\ge6$. Allow simultaneous changes of at most $e=2^{-64}$ in every independent real and imaginary coordinate of Hermitian $U$, every coordinate of $G$, and the shift $s$ restricted to $s\ge0$. Even zero entries may vary. These are boxes in the **parameters**. Positive $s$ gives positive definite $V$ arbitrarily close to the singular face.

The operator norm changes in $U,G$ are at most $10e$ by the Frobenius bound. At the centre $\|G\|_F^2\le40$, so the change in $V$ is at most $(14+10e)10e+e\le142e$. Also $U$ remains positive definite. Both traces are averages of products with $nq$ factors $U$ and $q$ factors $V$. Expanding each perturbed product and bounding terms with at least one change gives a common error at most

$$5\left((4+10e)^{16}(41+142e)^4-4^{16}41^4\right)<1/4.$$

Consequently $p-T>11/2$ throughout each box. The changed matrices can have complex entries even at real centres.

A second exact search takes each of the 120 singular winners per scan to the opposite face $s=2^{-64}$, where $V$ has smallest eigenvalue $2^{-64}$. Scaling $V$ by $2^{64}$ clears its denominators and multiplies both $p$ and $T$ by $2^{64q}$. Rechecking the principal minors and trace coefficients there leaves 1585 and 20389 as the respective minimisers of $p/T$ among those shifted inputs. The [replay](results.txt) records both ratios in full.

## A family reaching the singular boundary

Let $U=\operatorname{diag}(1,2,4)$ and

$$V=\begin{pmatrix}1+s&-it&0\\it&t^2+s&0\\0&0&2+s\end{pmatrix}.$$

Dropping the last coordinate gives the two-dimensional family. Its leading block is $(1,it)^\top(1,-it)+sI$. The third coordinate adds equally to $p$ and $T$. For each mixed split above, $\binom{m}{k}(p-T)$ has degrees at most $2q,q$ in $t,s$. Exact tensor interpolation recovers **every** monomial coefficient. They are all nonnegative and the coefficient of $t^2s^0$ is positive. This proves the sign over the whole quadrant $t,s\ge0$, including equality at $t=0$.

At $t=1$, $n=k=4$, the two long-run winners are the endpoints $s=0,1$ up to a swap and conjugation of the first block. Write $C(s),D(s)$ for $c_4,T$ of that block. In ascending powers of $s$, interpolation gives

- $C=(17783170,41838440,39269580,18350360,4587590)$
- $D=(83521,297092,410694,262148,65537)$

The scalar block contributes $H=70\cdot4^{16}(2+s)^4$ to $c_4$. Hence $H\le70E\le70T=H+70D$ for $s>0$. On $[0,1]$, the constant term outweighs the absolute sum of the negative coefficients in each of $10^6(C-70D)-(H+70D)$ and $H-150000C$. This yields

$$1+\frac1{1000000}<\frac{p}{E}<1+\frac1{150000}\qquad (0<s\le1).$$

The verifier also checks the positive definite pair at $s=2^{-64}$ after clearing denominators. Here binary64 round-to-nearest changes the domain of the question. Since $0<s<2^{-53}$, both copies of $1+s$ round to $1$. The leading determinant $(1+s)^2-1=s(2+s)>0$ becomes zero and the matrix logarithm ceases to exist. The rational input still satisfies the displayed bounds. These are local and family-specific statements. The search cannot establish the conjecture on the full cone.

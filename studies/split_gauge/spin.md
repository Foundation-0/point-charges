# Splitting pair coefficients in physical chains

Let $P_i$ be the maximal-spin projector starting at site $i$, of range $r=2$
for spin-1 AKLT and $r=3$ for spin-½ Majumdar–Ghosh (MG). Each local term
has coefficient one. Take $H=\sum_iP_i$ on a ring and use even rings for
MG. Its alternating singlet product is killed by every $P_i$. For AKLT,
place a singlet on each bond between virtual qubits and symmetrise the
two qubits at each site. The resulting vector is nonzero since its
symmetric-tensor polynomial is the product of nonzero bond determinants.
Each four-qubit symmetrisation kills the bond singlet it contains.

## Results

Here $n$ counts sites in an open test window, $k=n-r+1$ counts projector
starts and $N\ge 2k-1$ is the ring size. The split column certifies
$H^2\succeq\alpha H$. Positive entries give lower bounds on the periodic
gap. The uniform column gives *strict upper bounds on the coefficient
attainable by equal sharing at each distance*. Both columns use the same
local matrix test.

| Model | $n$ | $k$ | Uniform upper | Split $\alpha$ |
|---|---|---|---|---|
| AKLT | 4 | 3 | 219/1000 | 141/500 |
| AKLT | 5 | 4 | 243/1000 | 17/50 |
| AKLT | 6 | 5 | 267/1000 | 43/125 |
| MG | 6 | 4 | −57/1000 | −13/500 |
| MG | 7 | 5 | −11/100 | 13/200 |
| MG | 8 | 6 | 11/500 | 13/125 |

The negative six-site MG entry measures a failure to certify a gap.
The dual below proves **seven sites are necessary and sufficient** in
this class. General local semidefinite programmes have more freedom,
as in the [hierarchy of Rai et al.](https://arxiv.org/abs/2411.03680).
The comparisons here concern these particular finite-window tests.

The independently checked open gap at each length belongs to
$[b/10000,(b+1)/10000)$ with the following integers $b$.

| Model | 3 | 4 | 5 | 6 |
|---|---|---|---|---|
| AKLT | 5000 | 4489 | 4132 | 3984 |
| MG | 10000 | 6666 | 4029 | 4071 |

For example, using even the *upper* endpoint $797/2000$ at six AKLT
sites gives $397/1600$ by Knabe and $3579/12800$ by
[Gosset–Mozgunov](https://arxiv.org/abs/1512.00088). These follow by
substitution in $(5\gamma-1)/4$ and $(245\gamma-35)/224$ respectively.
The latter uses weights $(5,8,9,8,5)$. The direct six-site certificate
improves on both bounds. For MG, projectors two starts apart overlap,
so a nearest-neighbour criterion cannot be applied directly.

## Local matrix test

Choose a real symmetric $k\times k$ matrix $A$ with
$q_d=\sum_{i=1}^{k-d} A_{i,i+d}$. Require $q_d=1$ for $1\le d<r$,
$q_d\le 1$ for $r\le d<k$ and

$$
M(A)=\sum_{i,j=1}^k A_{ij}P_iP_j\succeq0.
$$

Summing translates gives a diagonal coefficient $\mathrm{tr}(A)$ on
$H$ and coefficient $q_d$ on each distance-$d$ anticommutator. Every
unordered pair at distance below $k$ has a unique short orientation
because $N\ge 2k-1$. Add the missing disjoint terms with nonnegative
coefficients, using $\{P_i,P_j\}=2(P_iP_j)^*(P_iP_j)$ for commuting
projectors. This gives $H^2-(1-\mathrm{tr}(A))H\succeq0$.

In the search, take every $q_d=1$ for $d>0$. Any smaller allowed
coefficient could be increased by adding a positive commuting product.
The equal-sharing comparison has $A_{ii}=(1-\alpha)/k$ and
$A_{i,i+d}=1/(k-d)$ for $d>0$. Its feasibility decreases monotonically
with $\alpha$. The split instead varies the edge entries independently
on each superdiagonal. For instance, the five-site AKLT certificate is

$$
1000 A =
\begin{pmatrix}
64 &198&500&1000\\
198&266&604&500\\
500&604&266&198\\
1000&500&198&64
\end{pmatrix}.
$$

The trace gives $1-660/1000=17/50$. The physical matrix $M(A)$ is
positive even though $A$ itself has a negative principal minor.

## A six-site obstruction for MG

Use the sector of three up spins. For three vectors $v_a$ specified in
[spin.py](spin.py), form $B^a_{ij}=\langle P_iv_a,P_jv_a\rangle$.
The vectors have definite reflection parity, so each $B^a$ is
centrosymmetric. Let $u_a=B^a_{11}-B^a_{22}$ and
$w_a=B^a_{12}-B^a_{23}$. The verifier orients $u\times w$ to give
three strictly positive weights $t_a$. It checks that
$B=\sum_at_aB^a$ has $B_{ij}=b_{|i-j|}$, $b_0>0$ and $b_3\ge0$.
Every feasible four-term mask, even without reflection symmetry, satisfies

$$
0\le \sum_a t_a\langle v_a,M(A)v_a\rangle
 = b_0\mathrm{tr}(A)+2(b_1+b_2+q_3 b_3).
$$

Consequently
$\alpha\le 1+2(b_1+b_2+b_3)/b_0
=-126848155771763737573/5395761420797186599653<-23/1000$.
Zero-padding embeds any shorter admissible mask into four terms.
This obstruction constrains these quadratic certificates alone.

## Reproduction and verification

Run `python3 -I -B studies/split_gauge/spin.py` from the repository root.
Each model row of [search.txt](search.txt) gives the model, site count
and common denominator. On successive superdiagonals from distance one
outwards, read the independent numerators from the left edge towards
the centre. Reflect each edge and divide the remaining total equally
between the central entries. The last numerators specify the diagonal
from edge to centre, including its centre.

The verifier generates the product basis by digit sum. In each local
sum sector the projector is $vv^T/(v^Tv)$ where $v$ has equal entries
except for AKLT at total magnetisation zero, where $v=(1,2,1)$. These
vectors follow by repeated total spin lowering of the highest weight.
Digit complementation exchanges opposite magnetisations. For each
remaining sector the verifier checks reflection invariance and uses
both parities. With $R$ the reversal permutation, take one index $i$
per orbit and columns $e_i\pm e_{Ri}$. A fixed point contributes
$2e_i$ to the even basis only. Half the congruence has entries
$M_{ij}\pm M_{i,Rj}$, including at fixed points.

For every positive block the verifier computes rational $LDL^T$,
checks null pivots have zero residual row and reconstructs each original
entry. For open gaps it applies the same test to $h^2-\gamma h$ with
$h=\sum_{i=1}^kP_i$. A failed pivot in any sector excludes the upper
endpoint. The uniform comparison uses the same rejection test.

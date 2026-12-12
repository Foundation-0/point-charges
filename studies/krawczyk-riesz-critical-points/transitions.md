# Where a minimum becomes a saddle

Start with antipodal poles and a regular simplex in their equator. The configuration is stationary for every exponent, because each vertex sees a resultant parallel to its radius. As the repulsion steepens, there is exactly one positive exponent at which the minimum loses stability. On $S^2$, $S^3$ and $S^5$ the index jumps by two, three and five respectively. A pentagonal equator on $S^2$ gives another example whose crossing is exactly $s=2$.

[transitions.py](transitions.py) checks the endpoint indices on the full rotation quotient. The first pole is the chart axis. Equatorial chart coordinates equal the transverse Cartesian coordinates, and the last vertex is the opposite pole in its own chart. For a regular simplex of dimension $m$, column $j$ starting at zero has diagonal entry

$$
b_j=\sqrt{\frac{(m+1)(m-j)}{m(m-j+1)}}
$$

and entries $-b_j/(m-j)$ below it. The resulting Gram matrix has diagonal 1 and off-diagonal $-1/m$. Truncating each radical on a grid of step $2^{-100}$ keeps the exact coordinates strictly inside the same box of radius $2^{-68}$ at both exponents. The pentagon uses the same construction with explicit trigonometric values. This identifies which root the verifier encloses at each end. The following reduction explains what happens between them.

For the simplex equators the following integers give the open brackets $(k/2^{24},(k+1)/2^{24})$ for the unique crossing. The pentagonal equator is tested at $2\pm 2^{-24}$.

| Sphere | Charges | $k$ | Index change |
|---|---:|---:|---:|
| $S^2$ | 5 | 354789849 | 0 to 2 |
| $S^3$ | 6 | 495651722 | 0 to 3 |
| $S^5$ | 8 | 845467902 | 0 to 5 |

## A common second variation

Write $a=1+s/2$. For a pair with inner product $c$, rescale the energy by a positive constant so the derivative with respect to $c$ is $(1-c)^{-a}$. This includes log energy at $a=1$. Along geodesics with initial velocities $v_i,v_j$ the pair contributes

$$
(1-c)^{-a}\left(\frac{a}{1-c}(v_i\cdot x_j + x_i\cdot v_j)^2
 + 2v_i\cdot v_j-c(|v_i|^2+|v_j|^2)\right).
$$

Let the $n$ equatorial vertices $x_i$ lie in $\mathbb R^m$ with $\sum_i x_i=0$ and $\sum_i x_ix_i^T=(n/m)I$. Write their velocities as $(u_i,t_i)$, with $t_i$ axial. Set $V=\sum_i u_i$. For pole velocities $p_+,p_-$ put $W=p_++p_-$ and $D=p_+-p_-$. Summing the pairs involving a pole gives

$$
C|W|^2+2V\cdot W+2a\sum_i(t_i+x_i\cdot D/2)^2,
\qquad C=2^{-a}+an/(2m).
$$

An infinitesimal rotation mixing the axis with the equator sets $D=0$, leaving only equatorial rotations to remove.

## Simplex equator

Take $n=m+1$, $m\ge2$ and $r=m/(m+1)$. The equatorial pairs give

$$
r^a\left(|V|^2+\left(\sum_i t_i\right)^2+ar\sum_{i<j}\delta_{ij}^2\right),
\qquad \delta_{ij}=u_i\cdot x_j+x_i\cdot u_j.
$$

The row sums of $\delta$ equal $x_i\cdot V$. Among symmetric zero-diagonal matrices with these sums, the off-diagonal entries $(x_i+x_j)\cdot V/(m-1)$ minimise the sum of squares, because the residual has zero row sums and is orthogonal to this matrix. The minimum is $n|V|^2/(m(m-1))$. It is attained by $u_i=m(I-x_ix_i^T)V/(n(m-1))$. When $\delta=0$, the row sums force $V=0$, so the assignment $x_i\mapsto u_i$ preserves the unique linear relation among the vertices. Its linear extension is skew by $\delta=0$ and tangency, hence is a rotation.

After removing rotations and positive squares, the remaining form consists of $m$ copies of the same two-variable block with diagonals $r^a(1+a/(m-1))$ and $C$, and off-diagonal 1. Consequently the index is zero for $F(a)>1$ and $m$ for $F(a)<1$, where

$$
F(a)=r^a\left(1+\frac{a}{m-1}\right)\left(2^{-a}+\frac{a(m+1)}{2m}\right).
$$

For $1\le a\le2$, the first two factors have log-concave product with equal endpoint values $m^2/(m^2-1)>1$. The last factor increases from a value above 1. For $2\le a\le 2m+2$ omit $2^{-a}$ to obtain a log-concave lower bound. At 2 this is $m/(m-1)$ and at $2m+2$ it is

$$
r^{2m+2}\frac{3m+1}{m-1}\frac{(m+1)^2}{m}
\ge (2/3)^6\cdot3\cdot(9/2)>1,
$$

using the increase of $(1-1/x)^x$ for $x>1$. Beyond this interval $(\log F)'<-1/(m+1)+2/a\le0$, and $F$ tends to zero. The crossing is unique and transverse.

## Polygonal equator

Now take $m=2$ and a regular $n$-gon with $n\ge5$. Let $c_k=\cos(2\pi k/n)$ and $J$ denote a quarter turn. With $u_i=q_i Jx_i$, the equatorial angular form is a sum of $(q_i-q_j)^2$ with positive weights $w_k=(1-c_k)^{-a}(a+(a-1)c_k)$ for $k=j-i$. Only the first Fourier harmonic contributes to $V$. Its eigenvalue is $\sum_{k=1}^{n-1}w_k(1-c_k)$ and its squared norm is $2|V|^2/n$. The terms $k=1,n-1$ alone therefore give a coefficient at least $4a/n$ on $|V|^2$. Since $C>na/4$, coupling to $W$ preserves positivity. The constant angular mode is a rotation.

The axial eigenvalues on harmonics $0\le\ell\le\lfloor n/2\rfloor$ are

$$
2a+\sum_{k=1}^{n-1}(1-c_k)^{-a}(c_{\ell k}-c_k).
$$

The first two are positive. For $n=5$ the last, of multiplicity two, reduces to

$$
h(a)=2a-\sqrt5\left[(1+1/\sqrt5)^a-(1-1/\sqrt5)^a\right].
$$

It vanishes at $0,1,2$ and has strictly negative third derivative. Quadratic interpolation at those three zeros gives $h(a)=h'''(\xi)a(a-1)(a-2)/6$ for some intermediate $\xi$. Thus the pentagonal bipyramid has two genuine quotient null modes for log energy and at $s=2$, is a strict local minimum for $0<s<2$, and has index two for $s>2$. The endpoint checks straddle the singular exponent. They certify a change of stability and do not count any other branches through it.

### Why the eight-, ten- and twelve-charge bipyramids have constant index

For $n=6,8,10$ equatorial vertices, write $c=c_1$ and $z_k=1/(1-c_k)$. Then $z_1\ge2$ and $2a<3z_1^{a-1}$ because $\log2>2/3$. In each axial eigenvalue with $\ell\ge2$, the sum is at most $-3z_1^{a-1}$.

* For $\ell=2$, the summands are $-(2c_k+1)z_k^{a-1}$. The two nearest neighbours contribute $-(4c+2)z_1^{a-1}$. Positive terms occur only at the antipode and possibly its two neighbours, totalling at most $(4c-1)z_1^{a-1}$.
* For $\ell\ge3$, the nearest two contribute at most $-8c(1+c)z_1^{a-1}$ since $c_\ell\le c_3$. Here $8c(1+c)\ge n$ by substitution. Each of the remaining $n-3$ terms is at most $z_1^{a-1}$ since $c_{\ell k}\le1$.

Counting real modes gives constant index $n-3$ for every $s\ge0$. The verifier also checks these three indices directly at $s=2$.

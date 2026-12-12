# Parity cubes and the two-angle instability

The four-cube at $t_4^*=\sqrt5-2$ is a **strict global minimum on the curve**
and a **saddle on the product of spheres** for every $s>0$ and for logarithmic
energy. There is no critical exponent separating these behaviours. The six-cube
has a different minimum for each $s$, always strictly below its corner balance
$t_6^*=(\sqrt7-2)/3$.

## Configuration and arithmetic

Take $k=2\lfloor m/2\rfloor$, $\eta=(1^{k/2},(-1)^{k/2},0^{m-k})$ with
superscripts denoting repetition, and $0\le t<1$. For each sign vector
$\sigma$ include the unit vector

$$
p=\prod_{i=1}^{k}\sigma_i,\qquad
x_i(\sigma)=\frac{\sigma_i(1+p\,t\eta_i)}{\sqrt{m+kt^2}}.
$$

The configurations consist of the $2^m$ corners. Auxiliary rays used to
subdivide covering cells carry no charge. In odd dimensions we choose a
neutral final coordinate and omit its sign from $p$ to keep antipodal symmetry.
The conclusions for $m=3,5$ depend on this choice.

Let $f(z)=(2-2z)^{-s/2}$, or $f(z)=-\log(2-2z)/2$ for log energy.
Sum $f(x_i\cdot x_j)$ over unordered pairs of distinct points. Write
$g(z)=f(z)+f(-z)$ and $F(y)=g(\sqrt y)$. All nonconstant coefficients
of $F$ are strictly positive for both potentials by the binomial and
logarithm series. Thus $F$ is strictly increasing and strictly convex on
$[0,1)$.

[energy.py](energy.py) groups squared chords as $q=4P/D$, $D=m+kt^2$.
Suppose $i,j$ signs change among the larger and smaller coordinates of one
corner, and $e$ neutral signs change. Put $h=i+j$. Then

$$
P=\begin{cases}
h+e+2(i-j)t+ht^2 & h\text{ even},\\
h+e+(k-h)t^2 & h\text{ odd}.
\end{cases}
$$

The multiplicity is $2^{m-1}\binom{k/2}{i}\binom{k/2}{j}$. Omit $h+e=0$.
The program also subtracts coordinates for every pair to verify the
polynomials. Differentiating $qD=4P$ twice gives the inputs to the ordinary
chain rule. Every derivative in [energy.tsv](energy.tsv) is with respect to
$t$ along this curve. The last column encloses its unique minimiser.
Rational entries are exact and brackets are closed rational intervals.
Square roots use integer square roots on a $2^{-96}$ grid. After reduction
to $1\le x\le2$ the logarithm uses $z=(x-1)/(x+1)$ and the first 24 terms
of $2\operatorname{atanh}z$, with remaining sum at most
$2z^{49}/(49(1-z^2))$.

## Four-cube on the curve

Put $c=(1-t^2)/(1+t^2)$, $u=c/2$ and $v=2t/(1+t^2)$. Pair counting gives

$$
E=8\left[f(-1)+4f(0)+4F(u^2)+F(v^2)\right].
$$

Since $4u^2+v^2=1$, strict convexity gives the unique minimum at
$u=v=C=1/\sqrt5$. For $s=2$ the curve is
$18+32/(1-u^2)+2/u^2$. At balance the values for $s=2,4,6$ are
$68,46,283/8$, respectively. The second derivative is
$\frac{32}{25}(9+4\sqrt5)F''(1/5)>0$. For log and $s=2,4,6$ this is
$9+4\sqrt5$ times $1,5,65/4,525/16$.

## A descent direction for every exponent

At balance the coordinates have squared magnitudes $a=(1+C)/4$ and
$b=(1-C)/4$ so $2\sqrt{ab}=C$. Summing over signs gives
$\sum_x xx^\top=4I$. For each $x$ the other points have inner products
$-1,0,\pm C$. Antipodal pairing and the frame identity imply
$\sum_{y:\,x\cdot y=C}y=x/C$. The zero shell sums to zero. Thus the
tangent gradient vanishes for every potential above.

Rotate each point in the first coordinate plane by
$\sigma_1\sigma_2\theta_p$. Set $X=\theta_+-\theta_-$ and
$Y=\theta_++\theta_-$. For equal parity only the pairs differing in one
sign in each half move relative to one another. For opposite parity the
first two sign pairs are parallel or perpendicular. Counting these three
cases gives the angle-dependent part of the energy

$$
8[g(2a\sin(2\theta_+))+g(2b\sin(2\theta_-))]
+16g(C\cos X)+8[g(C+C\sin Y)+g(C-C\sin Y)].
$$

The program enumerates these signs independently in the twist check.
The second variation at zero in direction $(X,Y)$ divided by
$16g''(0)$ is

$$
\left(\frac3{10}-\frac{Cg'(C)}{g''(0)}\right)X^2
+CXY+\left(\frac3{10}+\frac{C^2g''(C)}{g''(0)}\right)Y^2.
$$

Both derivative ratios increase with $s$ because $g''(z)/g''(0)$
is the even part of $(1-z)^{-2-s/2}$ and $g'(0)=0$. The log case gives
the same normalised formula at $s=0$. From log through $s=2$ the two
diagonal coefficients are at most $1/20$ and $37/40$ respectively.
Taking $(X,Y)=(1,-C/2)$ gives at most $-3/800$. For $s\ge2$ the
direction $(1,0)$ gives at most $-1/80$. Together with the positive
curve curvature this proves the saddle assertion independently of
spectral binning.

## Six-cube separation for all exponents

Use $c,v$ as above and put $y=v^2$, $A=(1+2v)/3$, $B=(1-2v)/3$,
$D_0=2c/3$. Then

$$
E/32=f(-1)+20f(0)+9g(1/3)+6g(D_0)+3g(A)+3g(B).
$$

The largest inner product of distinct corners is $\max(A,D_0)$.
Their crossing gives $t_6^*$, $v_*=(\sqrt7-1)/4$ and
$A_*=D_{0*}=(\sqrt7+1)/6$. This is a statement about corners alone.
In $y$, the term $g(D_0)=F(4(1-y)/9)$ is strictly convex.
The sum $g(A)+g(B)$ has nonnegative coefficients in $y$ by even
expansion around $1/3$, so the whole energy is strictly convex in $y$.

Write $g(z)=\sum_{j\ge0}d_jz^{2j}$. For $0<y\le v_*^2$ we have $B>0$.
The contribution of $j\ge1$ to $d(E/32)/dy$ is

$$
\frac{2j d_j D_0^{2j-1}}v(R_j-R_1),\qquad
R_j=(A/D_0)^{2j-1}-(B/D_0)^{2j-1},\qquad R_1=2v/c.
$$

At balance $R_j$ increases strictly, so the derivative is positive.
At $y=1/8$ we have $R_2=R_1$ by substitution. The sequence is strictly
log-concave since the ratio $R_{j+1}/R_j$ decreases strictly by factoring
out $(A/D_0)^{2j-1}$. Hence $R_j<R_1$ for $j>2$ there. This proves a unique
minimum with $1/8<y_{\min}<v_*^2$ and $1/6<t_{\min}<t_6^*$.

In fact the minimiser increases strictly with $s$. At an interior minimum
$A<D_0$, so $R_j$ tends to zero. Strict log-concavity implies that the
nonzero summands at this root change sign once, from positive to negative.
For a larger exponent the ratios of new to old $d_j$ increase strictly
in $j$, since successive coefficient ratios are
$(2j+s/2)(2j+1+s/2)/((2j+1)(2j+2))$, also valid at log for $j\ge1$.
The reweighted sum is therefore negative, moving the root to the right.
The root depends continuously on the exponent by strict convexity
(use $(E_s-\binom{64}{2})/s$ at the log limit). It tends to the balance
as $s\to\infty$ since $E_s^{1/s}$ lies between the reciprocal shortest
chord and $\binom{64}{2}^{1/s}$ times that reciprocal.

The rational witness $t=4/19$ beats **both** $1/6$ and $t_6^*$ by more
than $1/100,1/40,1/14,1/5,2/5$ for log and $s=1,2,4,6$, respectively.
For example,

$$
E_2(4/19)=\frac{3077171841882636}{2554029179275},\qquad
E_2(t_6^*)=\frac{389284-29184\sqrt7}{259},\qquad
E_2(1/6)=\frac{14609956123748}{12117936425}.
$$

## Odd-dimensional extensions

For $m=3$ the variable part is $4[2g(a)+g(1-2a)]$ with
$a=1/(3+2t^2)$. Strict convexity of $g$ gives the unique minimum at $t=0$.

For $m=5$ the program certifies uniqueness separately at each listed
exponent. Set $r=1+s/2$, taking $s=0$ for log. Up to a positive factor,
the slope for $t<1$ is

$$
S(t)=(1-t)^{s+1}\sum_P \mathrm{mult}(P)
\frac{D'P-DP'}{P^r}.
$$

The factor cancels the pole for $P=2(1-t)^2$, leaving a continuous
extension to $t=1$. Symmetry gives $S(0)=0$. Adaptive rational
subdivision proves $S'<0$ on $[0,1/16]$, $S<0$ on $[1/16,1/5]$,
$S'>0$ on $[1/5,1/4]$ and $S>0$ on $[1/4,1]$.
The resulting minima are nonmonotone in the sampled exponent. The minimiser
for $s=4$ lies in $(23153,23154)/10^5$ and the one for $s=6$ lies in
$(23108,23109)/10^5$.

These five minimisers all admit a common descent direction away from the
curve. Replace the neutral raw coordinate by $\lambda\sigma_5$ before
normalisation. This adds $\lambda^2-1$ to $D$ and $e(\lambda^2-1)$ to $P$.
At $\lambda=1$ the energy derivative is a positive multiple of

$$
\frac1{16}\sum_P \mathrm{mult}(P)\frac{P-eD}{P^r}.
$$

On every certified minimum bracket the program bounds this expression
strictly below $-2/5$. Increasing the neutral weight therefore lowers
energy even where the derivative along the curve vanishes.

# 4. A necessary scale for the test

On the cylinder of [part 3](3-paths.md), use time as the transfer direction. Multiplying all positive $x$ links across a fixed cut on a spatial slice by the same center element defines a symmetry of the slice weight and commutes with transfer when applied simultaneously to the two layers. It preserves the physical space and fixes $\Omega$. Write $r_{\rm w}$ for the top eigenvalue of $K$ in the sector transforming like the fundamental winding trace. The convention for the pullback can interchange the sector and its conjugate. Complex conjugation gives the same eigenvalue for both.

We prove that there exist $c_0>0$, $C<\infty$ and $b_0<\infty$ depending only on $N$ such that
$$
  r_{\rm w}\ge 1-C/\sqrt b\qquad
    (b\ge b_0,\ 6\le L\le c_0\sqrt b). \tag{15}
$$
This result has no small-ratio hypothesis. It tests a potential obstruction because the trace in (1) counts every physical sector.

## Trial function and the issue of its size

Let $H_y$ be the positive $x$ holonomy based at $(0,y)$ and put
$$
 f=\frac1{L+1}\sum_{y=0}^L\operatorname{Tr}H_y .
$$
This is a physical function of one slice with the indicated center character. The paths in distinct rows have disjoint edge sets. Applying the scalar version of (12) gives
$$
 \mathbb E|f(1)-f(0)|^2\le C L/((L+1)b)\le C/b . \tag{16}
$$
We need a uniform lower bound on $\mathbb E|f(0)|^2$. Center symmetry gives zero mean and by itself supplies no lower bound. All expectations through (20) are in the finite cylinder with large periodic time, uniformly in its period. Write $f=f(0)$ below.

## Transporting an infinitesimal rotation

Put $T_0=\lceil\sqrt b\rceil$. Work in temporal gauge with the seam outside $[-T_0-2R,T_0+2R]$. For $0\le x<L$ let $G_x$ be the product of the bottom $x$ links from $0$ to $x$ at $y=t=0$, excluding the link at $x$. Fix a traceless Hermitian $B$ of Frobenius norm one, and put $B_x=G_x^* B G_x$.

For each $x$, construct an array $A_{x,y,t}$ of traceless Hermitian matrices of norm at most one, on $0\le y\le R$ with the padded geometry of (14). Take a time interval with endpoints multiples of $R$ containing $[-T_0-1,T_0+1]$ and lying wholly in the gauge region. On the mesh of spacing $R$ assign $B_x$ at $y=0$ and at $y=R$ assign its parallel transport along the row of $y$ edges at that time. Forward transport along a product $Q$ sends $B'$ to $Q^* B' Q$. To halve the mesh, leave old vertices in place. At each new vertex round midpoint coordinates independently to either old neighbor with equal weights. Bring the assigned old values back by adjoint transport along paths from the new vertex to the chosen corners in a fixed coordinate order, and average. Only transverse links and $B_x$ enter. Along $y=0$ the value stays $B_x$. At time zero **all** values are the exact transports of $B_x$ along the $y$ line, since zero is an old time at every level and the two roundings along that line agree after transport.

Let $D_j$ be the maximum, over edges of mesh $j$ and positions $x$, of the root mean square discrepancy after straight transport. This is a maximum of norms in probability space. A change of paths around a rectangle costs at most twice the root mean square distance of its holonomy from identity, by unitary invariance and the norm bound on the transported matrix. This holds even for a matrix depending on the same links. The initial horizontal transports are exact, and vertical comparisons at $y=R$ use (14). Thus
$$
 D_R\le C R^{3/4}/\sqrt b,\qquad
 D_j\le\tfrac12D_{2j}+Cj^{3/4}/\sqrt b . \tag{17}
$$
For the recurrence, orient an edge from the endpoint old in its running coordinate to the one at the midpoint. Reorder the rounding paths to take this coordinate first, at the cost of at most one rectangle of sides at most $2j$ per path. Couple the other coordinate's rounding identically. Half the choices at the midpoint backtrack along the edge and agree exactly. The other half give the whole old edge along with a possible transverse step. Move the whole edge past that step by another rectangle of sides at most $2j$. The remaining discrepancy is that of an old edge, with weight one half. The triangle inequality in root mean square gives (17). Iteration yields $D_1\le C/\sqrt b$ since $\sum_{k\ge0}2^{-k/4}<\infty$.

## A measure-preserving change of reference variables

Write $\phi(t)=(1-|t|/T_0)_+$ near the origin and zero elsewhere on the time circle. Rotate each positive $x$ link by left multiplication by
$$
  \exp(i h F_{x,y,t}),\qquad F_{x,y,t}=\phi(t)A_{x,y,t}.
$$
Only real sites with $y\le L$ are varied. Transverse links and all remaining seam variables are fixed. For each column $x$ the coefficient depends on the $x$-oriented links only through the strictly earlier prefix $G_x$. This triangular change therefore preserves the product Haar reference in the gauge-fixed integral. It also defines a flow with the coefficients frozen along it. Indeed the transformed prefix is $\exp(i h x B)G_x$ by induction along the bottom row, so $B_x$ is unchanged. Let $V_B$ denote differentiation along this flow and set $D=b V_B S$ for the action sum in part 1. Invariance of the reference measure, applied to $D e^{bS}$, gives
$$
 \mathbb E D^2=-b\,\mathbb E V_B^2 S .
$$

For a varied face let $U,U'$ be its parallel $x$ links, $Q$ its transverse link at their tails, and $Q'$ the one at their heads, in matching orientations. Put $P=UQ'U'^*$, and denote the two coefficients by $F,F'$. The face trace is the real inner product of $P$ and $Q$. The change sends $P$ to $\exp(i h F)P\exp(-i h F')$. Its generator $\mathcal L X=i(FX-XF')$ is skew adjoint in this inner product, with norm at most two. The absolute second derivative at zero is at most
$$
 \|\mathcal L Q\|\big(\|\mathcal L Q\|+2\|P-Q\|\big).
$$
The first factor has root mean square at most $D_1+1/T_0$ by (17) and the cutoff, including at its endpoints. The plaquette discrepancy has root mean square at most $C/\sqrt b$ by part 3. At most $C L(L+1)T_0$ faces are affected. Summing and using Cauchy's inequality yields
$$
 \mathbb E D^2\le C L^2\sqrt b . \tag{18}
$$

## Response of the winding trace

Use the exact transport along time zero and cyclically permute each differentiated trace. For the loops based and transported as in (13),
$$
 V_B f=\frac{i}{L+1}\sum_{x=0}^{L-1}\sum_{y=0}^L
               \operatorname{Tr}(B\widetilde H_{x,y}).
$$
Thus (13) and the triangle inequality give
$$
 \|f-\operatorname{Tr}H\|_2+
 \|L^{-1}V_B f-i\operatorname{Tr}(BH)\|_2\le C L/\sqrt b . \tag{19}
$$
Here $\|\cdot\|_2$ denotes the probability norm. Pointwise $|V_B f|\le C L$ and $|V_B^2 f|\le C L^2$ by differentiating the products with frozen coefficients.

For an orthonormal traceless Hermitian basis the identity
$\sum_B|\operatorname{Tr}(BH)|^2=N-|\operatorname{Tr}H|^2/N$
follows by adjoining $I/\sqrt N$ and complexifying. Either $\|\operatorname{Tr}H\|_2\ge N/2$ or a fixed basis direction has $\|\operatorname{Tr}(BH)\|_2$ bounded below by a positive constant. Choose $c_0\le1$ small enough in (19). In the first case $\|f\|_2$ is bounded below. In the second case apply integration by parts to $\bar f V_B f$ with the Wilson weight. Equations (18) and (19) give
$$
 c L^2\le\mathbb E |V_B f|^2
 \le \|f\|_2\big(\|V_B^2 f\|_2+\|D V_B f\|_2\big)
 \le C\|f\|_2 L^2(1+b^{1/4}).
$$
In both cases
$$
 \mathbb E|f|^2\ge c/\sqrt b . \tag{20}
$$

## Spectral consequence and limitation

Now let $M\to\infty$ at fixed $L,b$. The physical trace converges locally to the vacuum matrix element by trace class and simplicity at this fixed section. In particular (16) becomes
$2\langle f\Omega,(I-K)f\Omega\rangle\le C/b$,
and (20) gives $\|f\Omega\|^2\ge c/\sqrt b$. The vector is in the charged sector and orthogonal to the vacuum. Its Rayleigh quotient proves (15).

In fact this gives a gauge-invariant time-correlation bound. In the cylinder vacuum write $C_f(t)$ for the expectation of $\overline{f(0)} f(t)$. The mean vanishes by the cut symmetry. For $t\ge1$, the spectral measure of $f\Omega$, normalized by its squared norm, is a probability on $[0,1]$ with first moment at least $1-C/\sqrt b$. Jensen's inequality and (20) give
$$
 C_f(t)\ge C_f(0)(1-C/\sqrt b)^t\ge(c/\sqrt b)(1-C/\sqrt b)^t . \tag{21}
$$
Here $b_0$ is increased to make the base positive. The observable winds around the finite circumference.

Take $L=2s$ for the mixed section of (2). If $2s>c_0\sqrt b$, the required size bound already follows. Otherwise
$$
 p(s;\mathrm{FP})\ge R_s\ge r_{\rm w}^s
 \ge (1-C/\sqrt b)^s\ge e^{-2Cs/\sqrt b}
$$
for large $b$. Passing (2) forces $s\ge c_*\sqrt b$ for some $c_*>0$. In particular every sequence $s=o(\sqrt b)$ fails the test at sufficiently large $b$. This says nothing against exponential decay of the neutral plaquette at fixed $b$. The charged mode enters through the full physical trace in this particular sufficient test.

# Sharp planar velocity resolution by a square-root coupling

Denis Titov (DTitovAI) · PC-91487

## Statement and provenance

Let $\mu,\nu$ be probabilities on $[-1,1]^2$, with characteristic functions differing by at most $\epsilon$ on the unit Euclidean disk. Write $\Omega(\epsilon)$ for the supremal Euclidean $W_2$ under this constraint, and $L=\log(1/\epsilon)$. Then

$$
 \lim_{\epsilon\downarrow0}\frac{L}{\log L}\,\Omega(\epsilon)=2\pi.
$$


The [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14409) and the transfer from the aperture to a periodic moment problem are due to Xinglang Zhang and Zhiqing Cui. Their [pinned note](https://github.com/DelicateNorman/ballistic-velocity-resolution/blob/d26c4e9703de482742f4cff5cb83eca619cd8ee6/proof.pdf), §§1–3, gives the lower bound, the reduction and the replication construction. The contribution here is the missing upper bound for **every** periodic pair. I give the transfer in brief in §4 for clarity.

**Periodic theorem.** Let $\alpha,\beta$ be arbitrary Borel probabilities on the two-dimensional torus of period $2\pi$. If their Fourier coefficients agree on $|k|_1<n$, for a positive integer $n$, then for the shortest Euclidean distance on the torus

$$
 W_2(\alpha,\beta)\le 2\pi/n.
 \tag{1}
$$

The proof uses a joint distribution from a square root of a finite-rank positive operator. In particular neither independence of the coordinates nor absolute continuity is assumed.

## 1. An affinity estimate

For unit vectors $v_i$ in one finite-dimensional complex Hilbert space put $P_i=v_i v_i^*$ and let $A=\sum p_i P_i$, $B=\sum q_i P_i$, with nonnegative weights. We will use

$$
 \operatorname{Tr}(\sqrt A\sqrt B)\ \ge\ \sum_i\sqrt{p_i q_i}.
 \tag{2}
$$

This is the half-power case of joint trace concavity, a standard instance of [Lieb's theorem](https://www.math.uni-leipzig.de/~wirth/notes_of_trace_inequalities.pdf). Here is an elementary proof covering singular operators and nonorthogonal vectors.

On the matrix space with Hilbert–Schmidt inner product let $L_C X=CX$ and $R_C X=XC$. Set $T=\sum \sqrt{p_i q_i}\,L_{P_i}R_{P_i}$. Then $T\ge0$ and

$$
 \begin{pmatrix}L_A&T\\T&R_B\end{pmatrix}\ge0 .
$$

Indeed it is the sum of such blocks for each $i$. On simultaneous eigenspaces of the two commuting projections $L_{P_i}$ and $R_{P_i}$ the assertion reduces to positivity of a scalar two-by-two matrix. Add $\delta I$ to both diagonals to obtain positive definite $C=L_A+\delta I$ and $D=R_B+\delta I$. The Schur complement gives

$$
 (C^{-1/2}TC^{-1/2})^2\le C^{-1/2}DC^{-1/2}.
$$

Taking positive square roots preserves order, as follows from the integral of $X(X+tI)^{-1} t^{-1/2}/\pi$ over $t>0$, using order reversal of positive definite inverses. Because $C,D$ commute, this implies $T\le C^{1/2}D^{1/2}$. Send $\delta\downarrow0$ and test against the identity matrix. Since $\operatorname{Tr}P_i^2=1$, this proves (2).

## 2. A single coupling for both coordinates

Suppose for now that the two laws match below integer cutoff $K$. Let $\Lambda\subset\mathbb Z^2$ be finite with $\ell^1$ diameter at most $K-2$. Put nonnegative amplitudes $h_j$ on it, extended by zero outside it and normalized by $\sum h_j^2=1$.

For each law $\lambda=\alpha,\beta$ take the unit vectors $v_j^\lambda(x)=e^{ij\cdot x}$ in $L^2(\lambda)$. The families for $j\in\Lambda$ have the same Gram matrix by the moment constraints. Consequently they can be written as $J_\lambda v_j$ with $J_\lambda$ isometries from one abstract span, quotienting by the common null space if necessary. Define on this span

$$
 A=\sum h_j^2 v_j v_j^*,\qquad
 T_0=J_\alpha\sqrt A J_\beta^*.
$$

The map $T_0:L^2(\beta)\to L^2(\alpha)$ has a finite sum kernel $t(x,y)$ in the convention $T_0 f(x)=\int t(x,y)f(y)\,d\beta(y)$. Use

$$
 d\gamma(x,y)=|t(x,y)|^2\,d\alpha(x)d\beta(y).
$$

Its first marginal is $\alpha$, since the diagonal of $T_0 T_0^*=J_\alpha A J_\alpha^*$ is $\sum h_j^2 |v_j^\alpha(x)|^2=1$. The other marginal follows from $T_0^*T_0$ in the same way. These are finite sums in fixed representatives of the basis vectors, so the diagonal identities hold almost everywhere even for singular laws.

For either coordinate vector $e$ the enlarged set $\Lambda\cup(\Lambda+e)$ has diameter at most $K-1$. Thus one may extend the common realization to that set, separately for each $e$. The operator $T_0$ stays the same because $A$ and its square root extend by zero. Translation of the indices by $e$ is an isometry between the old and shifted spans, implemented for each law by multiplication by $e^{ie\cdot x}$. Hence $e^{ie\cdot(x-y)}t(x,y)$ is the kernel obtained in the enlarged realization from $\sqrt{A_e}$ with $A_e=\sum h_{j-e}^2 v_j v_j^*$. The Hilbert–Schmidt inner product of the original and modulated kernels is

$$
 \int e^{ie\cdot(x-y)}\,d\gamma
 =\operatorname{Tr}(\sqrt A\sqrt {A_e})
 \ge \sum_j h_j h_{j-e}
$$

by (2). In particular **the same coupling** satisfies

$$
 \int \sum_{i=1}^2 4\sin^2((x_i-y_i)/2)\,d\gamma
 \ \le\ \sum_{i=1}^2\sum_{j\in\mathbb Z^2}(h_j-h_{j-e_i})^2 .
 \tag{3}
$$

## 3. The lattice diamond and the metric

Take an even integer $M\ge2$. Replace each law by the law obtained by drawing an original sample and then choosing a uniform preimage under $x\mapsto Mx$ on the torus. The new Fourier coefficients vanish off $M\mathbb Z^2$ and on this sublattice are the original ones at $k/M$. We can apply (3) with $K=Mn$ and $\Lambda=\{(u,v):|u|+|v|\le R\}$, where $R=K/2-1$.

Take $\theta=\pi/K$ and normalize

$$
 h_{u,v}\ \propto\ \cos(\theta(u+v))\cos(\theta(u-v))\quad\text{on }\Lambda .
$$

It is positive there and the formula vanishes on the first outside layer. Each nearest-neighbor step changes the pair $u+v,u-v$ by one of the four independent sign choices. Summing over neighbors therefore gives $4\cos^2\theta$ times the central value. The right side of (3) equals $4\sin^2\theta$ by summation by parts.

Push the coupling forward by multiplication by $M$ in both variables. For an individual lifted coordinate gap $t\in[0,\pi]$, the resulting shortest gap is at most $\min(Mt,\pi)$, and

$$
 \min(Mt,\pi)\ \le\
 \frac{\pi}{2\sin(\pi/(2M))}\,2\sin(t/2).
$$

For $t\le\pi/M$ this follows from concavity of the sine on the relevant interval. For larger $t$ use monotonicity. This estimate also handles rare long displacements in the coupling. Consequently

$$
 W_2(\alpha,\beta)\le
 \frac{\pi\sin(\pi/(Mn))}{\sin(\pi/(2M))}
 \ \longrightarrow\ 2\pi/n .
$$

This proves (1). The constant is sharp already for $n=2$ by the opposite diagonals of the four points $\{0,\pi\}^2$, as in the proposers' example. The laws put weight $1/2$ on each point of their diagonal. The coordinate marginals agree and every cross distance equals $\pi$.

## 4. Transfer to velocities

Here is the argument of Zhang and Cui in the planar case. Write $H=L/\log L$ and fix $0<\delta<1$. Constants in the following estimates are independent of the laws.

**Upper bound.** Truncate the difference of the characteristic functions at total degree $r=\lceil(1+\delta)H\rceil$. On $[-1/\sqrt2,1/\sqrt2]^2$ the polynomial has sup norm at most $\epsilon+2(\sqrt2)^{r+1}/(r+1)!=e^{-L+o(L)}$. Each monomial coefficient has this bound times $\exp(O(r))$, by the product Chebyshev expansion on the box. Indeed cosine orthogonality bounds each expansion coefficient by four times the sup norm, and the Chebyshev recurrence bounds the coefficient sums exponentially. Multiplying by at most $n!$, where $n=\lfloor(1-\delta)H\rfloor$, shows all moment differences of total degree below $n$ are at most $e^{-\delta L+o(L)}$.

Map each coordinate $v_i$ independently to a fair choice of $\pm\arccos v_i$. Products of Chebyshev polynomials give the same exponential bound on the torus Fourier differences below $n$. Make them exactly zero by forming the real trigonometric polynomial with these difference coefficients and all other coefficients zero. Add its negative part against normalized Haar measure to the first law, and its positive part to the second. The common added mass is at most $e^{-\delta L+o(L)}$, since there are $O(n^2)$ coefficients and the constant is zero. Renormalizing costs $o(1/H)$ in $W_2$ for each law by keeping the shared mass and bounding the rest by the torus diameter. Coordinatewise cosine is 1-Lipschitz and recovers the original laws before correction. Thus (1) gives $\limsup H\Omega\le 2\pi/(1-\delta)$.

**Lower bound.** Lift the diagonal example with $M=\lceil(1+\delta)H/2\rceil$ and $p=\lfloor\sqrt M\rfloor$. Multiply both lifted laws by the trigonometric polynomial

$$
 \prod_{i=1}^2 b_p^{-1}\left(\frac{1+\sin x_i}{2}\right)^p,\qquad
 b_p=4^{-p}\binom{2p}{p}.
$$

It averages to one in every fiber since $p<M$, so the two projections under multiplication by $M$ are unchanged. The weighted laws are at distance at least $\pi/M$ and agree below $N=2M-2p$. In the coordinate cube of fixed radius $0<s<\pi/2$ centered at $(\pi/2,\pi/2)$, cosine has inverse Lipschitz constant at most $1/\cos s$. The outside mass is bounded by $(2p+1)^2\cos^{2p}(s/2)$ because $b_p\ge1/(2p+1)$. Moving that mass to the center costs $o(1/M)$ before and after cosine. The cosine images therefore have $W_2\ge(\cos s)\pi/M-o(1/M)$. Their monomials of total degree below $N$ agree by the finite Fourier expansion of cosine powers. Taylor's bound $2(\sqrt2)^N/N!$ on the signal difference is at most $\epsilon$ eventually, since $N\log N=(1+\delta)L+o(L)$. Letting $s,\delta$ decrease to zero proves the lower bound and the asserted limit.

### Scope of the comparison

The cutoff here is in total frequency degree. The estimate controls quadratic transport for arbitrary correlated laws. The [circle comparison cited on the card](https://arxiv.org/abs/2612.02649) studies $W_1$ and a weighted discrepancy. The argument above does not require any extension of [Sakai's approximation results](https://doi.org/10.2969/jmsj/03310051) to mixed derivatives. It uses a different coupling for passing from exact Fourier agreement to $W_2$.

# A uniform high-mode perturbation estimate with a computable linear part

Supplement to [Theorems A–C](moments.md) · written proof for review.

## 1. Energy accounting

Let $v$ be the smooth flow from the unit-shell datum $b$. Let $u$ be any Leray–Hopf solution from $b+h$, $z=u-v$. Put $s(t)=\|\operatorname{sym}\nabla v(t)\|_{\infty,\mathrm{op}}$ and $G(t)=\int_0^t s$. Let $D(t)\ge0$ be the total energy defect of $u$, namely the initial kinetic energy less that at $t$ and the integrated viscous loss. The relative energy estimate retaining this defect reads
$$
 \|z(t)\|_2^2+2\nu\int_0^t\|\nabla z\|_2^2\,dr+2D(t)
 \le e^{2G(t)}\|h\|_2^2 .
$$
Indeed the strong energy equality and the weak equation tested against $v$, combined with the definition of $D$, give the left side exactly as $\|h\|^2-2\int_0^t\langle z,(z\cdot\nabla)v\rangle$. The bound follows by scalar Gronwall, without assuming energy equality for $u$.

Write $X_w=(Qw(T),\sqrt{2\nu}\nabla Qw|_{[0,T]})$ with the direct-sum space and spacetime $L^2$ inner product. The unit-shell balance, with $F$ as in [the main text](moments.md), gives
$$
 \|X_v\|^2=2F(v),\qquad
 F(u)-F(v)=\langle X_v,X_z\rangle
       +\tfrac12\|X_z\|^2+D(T)-\tfrac12\|h\|_2^2 .                 \tag{1}
$$
The subtraction of the initial high energy matters. We certify $e^{2G(T)}<2$ below, so the last three terms together have absolute value at most $\|h\|_2^2/2$. The [center maximum in issue 642](https://github.com/DTitovAI/physics-commons-research/blob/3cacb1b0a6171019ff57e3f63bd496949fb22437/pc-714-shell-minimax/proof.md) gives $F(v)<0.02293$. Consequently
$$
 |F(u)-F(v)|\le0.301\|h\|_2+\tfrac12\|h\|_2^2 .
$$

## 2. Recovering the linear contribution

Let $\mathbb P$ be the Leray projection, which here can include the mean mode. Put
$$
 L_v z=\nu\Delta z-\mathbb P[(v\cdot\nabla)z+(z\cdot\nabla)v].
$$
Integrate the adjoint in reverse time,
$$
 -\partial_t\psi=L_v^*\psi-2\nu\Delta Qv,\quad
 L_v^*\psi=\nu\Delta\psi+\mathbb P[(v\cdot\nabla)\psi-(\nabla v)^\top\psi],
 \quad\psi(T)=Qv(T).
$$
All coefficients and data are smooth, determined by $b,\nu$. Fourier Galerkin systems on the divergence-free subspace have the estimates below at every fixed order, with smooth bounds on $v$. Iterating the spatial energy estimates to higher orders gives bounded time derivatives by the equation. Compactness and the order-zero estimate give a unique smooth solution measurable in $b$. Integrate the weak equation against $\psi$. The terminal term and the forcing in the adjoint pair to give
$$
 \langle X_v,X_z\rangle=\langle\psi(0),h\rangle+
      \int_0^T\!\int (z\otimes z):\nabla\psi .
$$
Thus
$$
 \left|F(u)-F(v)-\langle Q\psi(0),h\rangle\right|
 \le \left[\tfrac12+\int_0^T e^{2G(t)}
  \|\operatorname{sym}\nabla\psi(t)\|_{\infty,\mathrm{op}}\,dt\right]\|h\|_2^2 .
                                                               \tag{2}
$$
Here and below $Q$ on an adjoint means retaining $|k|>1$, since $h$ has zero mean. The bracket is less than $5.5$. This controls even selections of weak continuations depending on extra variables. For $\mathbb E[h\mid b]=0$, the linear term has zero expectation. In general the mean of this single mixed pairing may instead be supplied or approximated from the initial data.

**Frequency separation.** If $h$ has support $|k|\ge K_0>3$, the certified bound $\||D|^3\psi(0)\|_2<20$ makes the linear term at most $20K_0^{-3}\|h\|_2$. Also $\nabla\phi(b)$ in Theorem B has no such modes. Hence $B$ works without conditional centering with extra error at most
$$
 20 K_0^{-3}\delta+5.87\delta^2 .
$$
For $K_0\ge20$ and $f=10^{-4}$ this gives less than $0.138$ percentage points including the rounded baseline. No frequency cutoff is imposed on the subsequent flow.

## 3. Numerical majorants for the reference flow

All the following strict comparisons are checked with rational arithmetic and upward rounding in [verify.py](verify.py). The earlier verification program is included as [verify_642.py](verify_642.py), with its SHA-256 checked. We use the notation and induction of [the earlier series certificate](https://github.com/DTitovAI/physics-commons-research/blob/3cacb1b0a6171019ff57e3f63bd496949fb22437/pc-714-shell-minimax/certificate.md). Its finite inequalities are replayed. Translation permits phases zero. Write $\rho=t/T$. The degree $n$ approximation has coefficients $t^{n-1}(p_n+\nu t d_n)$. Each monomial coefficient at $(k,\alpha)$ of either polynomial contributes at most
$$
 T^{n-1} |c_{k,\alpha}|\prod_l(3\alpha_l/n)^{\alpha_l/2}
$$
at $\rho=1$ before the viscosity factor. At earlier times multiply this by $\rho^{n-1}$ and, for $d_n$, by $\mu=10^{-6}T$. For derivative order $j$ multiply the coefficient bound by $|k|^j$. Sum these to bound the spatial supremum of the Frobenius norm of the ordered derivative tensor. To bound $q_j=\sup_t\||D|^j Qv(t)\|_2$, first sum at each $k$, then use the Euclidean norm over $|k|>1$. For $q_0$ only the terminal value is needed and we replace its bound by $\sqrt{0.04586}$ there.

For $n=1$ the flow term is the initial shear triple times $e^{-\nu t}$. For derivatives of order $j\ge2$ use $\sqrt3$ in Frobenius norm. For its strain use $1$: for each unit vector $\xi$ the absolute quadratic form is at most
$\sqrt3(\sum_{i<j}\xi_i^2\xi_j^2)^{1/2}\le1$.
For $n=2$ the exact term is $t e^{-2\nu t}p_2$, since each output has squared frequency two and each forcing factor decays at rate $\nu$. The three component products are sines times cosines with squared coefficients summing to at most three. The sum of squared ordered derivatives of a unit product at order $j\ge1$ is bounded by $2^{j-1}$, by splitting the binomial weights according to parity. Use $T\rho\sqrt{3\cdot 2^{j-1}}$ in the supremum bounds. For the spatial $L^2$ values use $\sqrt{3\cdot2^j}/8$ by orthogonality.

The finite approximation errors through degree fourteen together cost at most $3\cdot10^{-12}14^j$, even with the first two exact terms retained. For higher degrees use the bound $5\cdot10^{-6}$ on the sum of the scaled homogeneous Fourier norms at squared radius four. Restriction to squared radius three and $|k|\le n$ costs at most
$$
 5\cdot10^{-6}\rho^{14}\max_{15\le n\le40} n^j(3/4)^{n/2}.
$$
The sequence decreases past 40 for $0\le j\le5$ by the ratio test. In the positive-coefficient time polynomials replace $\rho^{14}$ by $\rho^{13}$. These estimates give polynomials bounding $s,D_2,D_3,D_4$, where $D_j$ is the spatial supremum of the Frobenius norm of $\nabla^j v$. They also give bounds for $q_2,\ldots,q_5$ throughout the interval.

## 4. The adjoint majorant

Let $y_j=\||D|^j\psi\|_2$ using the homogeneous multiplier for $j>0$ and the entire norm for $j=0$. In reverse time $\tau=T-t$,
$$
 \frac{d y_j}{d\tau}\le (j+1)s y_j+B_j+2\nu q_{j+2},
$$
where
$$
 B_0=0,\quad B_1=D_2y_0,\quad B_2=3D_2y_1+D_3y_0,\quad
 B_3=6D_2y_2+4D_3y_1+D_4y_0 .
$$
Differentiate using the full ordered derivative tensor. The leading transport integrates to zero. One derivative on the advecting velocity acts by the strain quadratic form in each of the $j$ derivative slots. The undifferentiated transpose-gradient multiplication gives one more strain term. All other contractions are bounded by Frobenius Cauchy–Schwarz. For $D_l$ with $l\ge2$ the binomial counts are $\binom jl+\binom j{l-1}=\binom {j+1}l$. The projection drops out against divergence-free derivatives. Regularize the norms at zero or integrate the upper differential inequalities. This proof applies directly in the finite Galerkin systems.

For unit $\xi$ and solenoidal Fourier coefficients use Cauchy–Schwarz on $\xi^\top\nabla\psi\,\xi$. With $p_k=(\xi\cdot k)^2/|k|^2$ this yields the factor $(\sum_{k\ne0}|k|^{-4}p_k(1-p_k))^{1/2}$ multiplying $y_3$. The weighted mean of $p_k$ is $1/3$ by cubic symmetry. By concavity and $\sum|k|^{-4}<18$ the factor is below 2. The lattice comparison enumerates the cube of radius 32 and uses $24m^2+2$ points at maximum coordinate modulus $m$ outside it, bounding the remaining series by an integral.

Split $[0,T]$ into 256 equal intervals of length $h_0$. On each use the **right** endpoint in forward time for the strain and $D_j$ bounds. The cumulative right sums give $G(T)<0.336269$. Start at $T$ with the terminal bounds $q_0,\ldots,q_3$ and move backwards. Within each step in increasing order $j=0,1,2,3$ replace the old bound by
$$
 \frac{y_j^{\rm old}+h_0(B_j^{\rm new}+2\cdot10^{-6}q_{j+2})}
      {1-h_0(j+1)s}.
$$
Indeed, integrate over any part of the step and take the supremum, using the already obtained lower-derivative bounds on the whole step. Every denominator is positive. Upper-bound the integral in (2) by $2h_0$ times the sum of these new $y_3$ bounds weighted by the exponential of twice the cumulative forward strain at the right endpoint. Exponentials use the Taylor sum through degree 20 and a geometric tail. This gives $y_3(0)<18.637$ and the bracket in (2) below $5.314$. The stated constants have been rounded outwards.

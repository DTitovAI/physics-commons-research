# Phase passage does not determine final relaxation, even with all first-entry laws fixed

Denis Titov · Independent researcher · PC-1359

## 1. Scope and results

The question separates passage through a phase transition from approach to the final equilibrium law. We use first entry into a specified low-energy phase, including time zero for initial mass there, and compare **mean** entry times. Our distance is the $L^2(\pi)$ norm of the density difference from one, where $\pi$ is the final Gibbs law. Its square is the Pearson chi-squared divergence. We give the following answers.

* In finite reversible dynamics a killed-generator calculation and a spectral test decide the two orders exactly, including degeneracies and ties. A condition on a monotone bath makes earlier passage imply smaller distance. We also characterize when the implication holds for **every** preparation with fixed initial probabilities inside the target.
* In a reversible family with a thermodynamic first-order transition, choose any finite list of distinct temperatures above the transition and cool to one temperature below it. The hotter preparations can have strictly smaller mean passage times, while their late distances occur in **any prescribed strict order**. In particular, a single bath can give both agreement and disagreement among pairs.
* Across all these choices of order, one can hold fixed the energy function, state space, equilibrium law, internal target rate, slow relaxation rate and **the entire first-entry law at every preparation temperature**. The adjustable quantity is how the exits into the new phase split between two states. The prescribed late orders also hold in total variation and relative entropy. An exact zero of one slow amplitude is possible.

The phase transition is a nonanalyticity of the limiting free energy. The ordering statements concern actual, sufficiently large finite systems. No assumption of spatial locality, continuous trajectories or a particular experimental realization is made.

## 2. Exact tests and conditions for agreement

Let $L$ be the backward generator of a finite irreducible continuous-time chain, reversible for $\pi>0$. Write $A$ for the target, $O=A^c$, both nonempty, and $\tau=\inf\{t\ge0:X_t\in A\}$. For an initial probability $p$ let $h_p=p/\pi-1$. Use distinct positive eigenvalues $0<\lambda_1<\cdots<\lambda_b$ of $-L$ and their orthogonal projections $\Pi_k$ in $L^2(\pi)$. Put $Q_k(p)=\|\Pi_k h_p\|_\pi^2$. Then

$$
T(p)=\mathbb E_p\tau=p_O^{\mathsf T}(-L_{OO})^{-1}\mathbf1,
\qquad
D_p(t)^2=\left\|e^{tL}h_p\right\|_\pi^2
=\sum_{k=1}^b e^{-2\lambda_k t}Q_k(p).
\tag{1}
$$

The first formula integrates the killed survival function $p_O^{\mathsf T}e^{t L_{OO}}\mathbf1$. Irreducibility gives exponential tails by a positive probability to hit $A$ in a common bounded time from each state. The second follows by reversibility of the density evolution. Thus for $T(p)<T(q)$ the desired strict implication holds for the pair exactly when the first different $Q_k$ is smaller for $p$. Equal lists give equal distances for all times. In particular the leading rate alone does not answer the question.

**A dynamical sufficient condition for Gibbs preparations.** Suppose the states are totally ordered by nondecreasing energy, $A$ is a lower interval and the bath has an order-preserving pathwise coupling. At inverse temperatures $\beta_f>\beta_c>\beta_h$ on cooling, $p_h$ strictly stochastically dominates $p_c$ if the energy is nonconstant. Indeed the likelihood ratio is increasing and nonconstant, and both laws have full support, giving a strict inequality on every nontrivial upper tail. The coupling orders the first entries in the same direction. Their means are strictly ordered since the initial target probabilities differ. For $t<\infty$,

$$
D_{p_h}(t)^2-D_{p_c}(t)^2
= (p_h-p_c)^{\mathsf T} e^{2tL}(h_{p_h}+h_{p_c})>0.
$$

The function on the right after evolution is increasing by the coupling. It is nonconstant by invertibility of the finite-time exponential and the initial likelihood ratios relative to $\pi$. Summation against the strictly ordered tails gives strict positivity. Thus the earlier preparation stays closer even before the late regime. Degenerate energy levels may be ordered arbitrarily provided the coupling condition holds.

**A universal condition independent of temperature parametrization.** Fix all initial probabilities on $A$ with remaining mass $w>0$. Vary the outside law over its entire simplex. Write $m=(-L_{OO})^{-1}\mathbf1$ and suppose $m$ is nonconstant. Let $k$ be the first eigenspace with $Q_k$ nonconstant on this simplex. It exists, since the sum of all the $Q_j$ has strictly positive curvature along each nonzero zero-sum direction. Choose a real orthonormal basis of eigenspace $k$ and let $\Phi(x)$ be the vector of its evaluations at $x$.

Earlier mean entry implies strictly smaller late distance for **all** such pairs if and only if both tests below hold.

1. On $O$, $\Phi(x)=a+b\,m(x)$ for constant vectors $a,b$, with $b\ne0$.
2. With $c=w a+\sum_{x\in A}p_x\Phi(x)$, one has
   $b\cdot(c+b\, w\min m)\ge0$.

Indeed $Q_k(p)=|\sum_xp_x\Phi(x)|^2$. If the implication holds, $Q_k$ cannot decrease when $T$ increases. At two interior points with the same $T$, perturb either in both directions of $T$ and take limits, obtaining equal $Q_k$. The quadratic coefficient in every direction $z$ with $\mathbf1^{\mathsf T}z=m^{\mathsf T}z=0$ on $O$ is therefore $|\sum_{x\in O}z_x\Phi(x)|^2=0$. This proves the affine representation by linear algebra. Nonconstancy gives $b\ne0$. Now $Q_k=|c+bT|^2$ on the closed interval of times. Its derivative must be nonnegative at the left end, which is test 2. Conversely these conditions give strict increase between any two distinct times, even if the derivative vanishes at the endpoint. Earlier eigenspaces are constant, so (1) proves sufficiency. For unconditioned Gibbs laws with different masses on $A$ use (1) directly.

## 3. A common thermal model and identical passage laws

Fix $m\ge2$ preparation temperatures, expressed as
$1/2<y_1<\cdots<y_m<1$ where $y=e^{-\beta}$ and Boltzmann's constant is one. Larger $y$ means hotter. Fix the final bath at $y_f=1/4$. Use a size parameter $N$ and the following energies and multiplicities.

| State or block | Energy | Number of microstates |
|---|---:|---:|
| $+$ | $0$ | 1 |
| $-$ | $0$ | 1 |
| $H_j$, $0\le j<m$ | $N+j$ | $2^N$ each |

The target is the low phase $A=\{+,-\}$, equivalently energy density below $1/2$. With $R(y)=(2y)^N$ and $S(y)=\sum_{j=0}^{m-1}y^j$ the partition function is $Z_N(y)=2+R(y)S(y)$. Thus $N^{-1}\log Z_N\to\max(0,\log2-\beta)$ and the one-sided limiting energy densities jump between one and zero at $\beta=\log 2$. Both preparations for each comparison lie on the high-temperature side, and the bath lies strictly on the low-temperature side. We retain the initial Gibbs probability $2/Z_N$ of already being in $A$.

Choose $r_j=j+1$ and biases $|b_j|<1$. A microstate in $H_j$ jumps to $\pm$ at rate $r_j(1\pm b_j)/2$. The reverse rate from that low state to **each** such microstate is this rate times $y_f^{N+j}$. The two low states exchange at rate $u>0$ in each direction. These are the only jumps. Detailed balance is immediate. One may use the same prescription with $y_f$ replaced by $y$ to prepare any Gibbs law. During cooling the generator is fixed and common to all preparations.

The chain lumps exactly to $m+2$ states with reverse rates $\rho h_j r_j(1\pm b_j)/2$, where $\rho=(2y_f)^N$ and $h_j=y_f^j$. Starting at a Gibbs law, probabilities within each block remain uniform. Thus the lumped and microscopic distances in (1), total variation and relative entropy are identical. For every $t\ge0$ and every preparation parameter,

$$
\Pr_y(\tau>t)=\frac{R(y)}{Z_N(y)}\sum_j y^j e^{-r_jt},
\qquad
T_N(y)=\frac{R(y)}{Z_N(y)}\sum_j\frac{y^j}{r_j}.
\tag{2}
$$

Neither expression contains $b_j$ or $u$. At each selected point the limiting mean is the average of $1/r_j$ with weights $y^j/S(y)$. Its derivative in $\log y$ is the strictly negative covariance of $j$ and $1/r_j$. Hence for every sufficiently large finite $N$ the selected hotter preparations have strictly smaller means. The same holds for any fixed quantile strictly between zero and one at sufficiently large $N$, since at each positive time the limiting survival is strictly decreasing in $y$ by the same covariance argument, and each limiting distribution has a positive density. We do not claim stochastic ordering at finite $N$. At zero time the differing Gibbs masses in $A$ matter.

## 4. Choosing the late order independently of passage

Fix $\lambda=1/2$. Seek a backward eigenfunction $\phi$ of $-L$ taking values $a_j$ at $H_j$ and $c\pm1$ at the low states. Given the vector $a$, set

$$
c=-\frac{\rho}{2}\sum_j h_j a_j,\quad
b_j=(1-\lambda/r_j)a_j-c,\quad
u=\frac{\lambda}{2}-\frac{\rho}{4}
  \sum_j h_j r_j\big[1-b_j(a_j-c)\big].
\tag{3}
$$

The first choice centers $\phi$ under the final law. The second gives $r_j(a_j-c-b_j)=\lambda a_j$. For the two low equations, half the difference of their left sides is
$2u+(\rho/2)\sum_j h_j r_j[1-b_j(a_j-c)]$, which must equal $\lambda$. This is the last choice in (3). The sum of the equations holds since both high-state equations and centering hold and the low states have equal stationary weights.

For bounded sufficiently small $a$ the rates are positive for large $N$. In the lumped generator as $\rho\downarrow0$ the high states feed the two low states without return. The limiting diagonal blocks of $-L$ have eigenvalues $r_j$ and $0,\lambda$. All are distinct. This convergence argument works uniformly for bounded admissible biases by taking convergent subsequences. Thus $\lambda$ is exactly the simple slowest positive eigenvalue for all sufficiently large $N$, with all remaining positive eigenvalues above $3/4$. Within-block zero-sum modes of the microscopic chain have rates $r_j$ and no effect on this conclusion.

For the Gibbs preparation at $y_i$, the unnormalized signed slow coefficient is the expectation of $\phi$, namely

$$
m_i=\frac{2c+R(y_i)\sum_j y_i^j a_j}{Z_N(y_i)}
=\sum_j M_{ij} a_j,\qquad
M_{ij}=\frac{R(y_i)y_i^j-\rho h_j}{Z_N(y_i)} .
\tag{4}
$$

The limiting matrix has rows $(y_i^j)_j/S(y_i)$ and is an invertible row-scaled Vandermonde matrix. At all sufficiently large finite sizes, any chosen list $v_i$ of signed values can therefore be realized up to a common small positive scale by choosing $a$ proportional to $M^{-1}v$.

**Even the internal rate can be held fixed.** Define
$B_\rho(a)=\sum_j h_j r_j b_j(a_j-c)$ using (3). This homogeneous quadratic form tends to $\sum_j h_j(r_j-\lambda)a_j^2$, positive definite. Fix a sufficiently small $\epsilon>0$. For any nonzero requested vector $v$ take
$$
 a=\epsilon\, M^{-1}v/\sqrt{B_\rho(M^{-1}v)} .
$$
Uniform positive definiteness ensures the required smallness of $a$ simultaneously in every direction. Equation (3) now has the same $u$ for every ranking. The rates into the low phase and their detailed-balance reverses change **only in their split**. Each chosen split is held fixed for all preparations. The total rates out of each high block are unchanged. The rates out of the individual low states need not coincide between different models.

By (1) the first squared coefficient is $m_i^2/\|\phi\|_\pi^2$. Choose positive distinct entries of $v$ in any order to prescribe the eventual distances. A selected entry may also be exactly zero, with nonzero remaining entries. Its relaxation lacks the slow mode altogether. This proves arbitrary strict rankings and, optionally, an exponentially faster member. For a strict order without such a cancellation the split can even be chosen independent of size for all sufficiently large sizes. Take the limiting interpolant and its limiting biases and use continuity of the simple slow eigenprojection in the lumped chain. Exact tuning of $\lambda$ at finite size is unnecessary for this last variant.

### Other notions of distance

For fixed finite $N$, write the density at time $t$ as
$$
1+ e^{-\lambda t} m_i\phi/\|\phi\|_\pi^2+o(e^{-\lambda t})
$$
uniformly over states. Total variation has leading coefficient proportional to $|m_i|$. Relative entropy has leading term $e^{-2\lambda t}m_i^2/(2\|\phi\|_\pi^2)$ by Taylor expansion and normalization. This also handles a zero amplitude against a nonzero one.

For nonnegative prescribed coefficients the order is stronger. For a density $g$ consider its upper Lorenz curve
$$
C_g(s)=\max\left\{\sum_x\pi_x w_xg_x:\ 0\le w_x\le1,\ \sum_x\pi_xw_x=s\right\}.
$$
Apply the same definition to the centered function $\phi$. Then $C_\phi(s)>0$ for $0<s<1$, because its nonincreasing rearrangement is nonconstant and has mean zero. The expansion of $C_g(s)$ has constant part $s$ and linear term $e^{-\lambda t}m_i C_\phi(s)/\|\phi\|_\pi^2$, by Lipschitz continuity of this maximization. Every possible breakpoint belongs to the finite set of subset masses of $\pi$, by sorting. The curves for larger $m_i$ therefore lie strictly above those for smaller $m_i$ at every interior breakpoint for all sufficiently late times and then on the entire open interval by linear interpolation. This supplies the late thermomajorization comparison without assuming all distances have quadratic expansions. As usual, larger upper curves mean greater departure from equilibrium. We claim no size-uniform threshold time in this argument.

## 5. One fixed reversible example with opposite outcomes

Take $N=24$, $m=3$, $y=3/5,7/10,4/5$, $r=(1,2,3)$, $a=(-7/20,1/2,0)$ and the exact rates (3). No interpolation or numerical fitting is needed. In this example $c=9\rho/80$ and $|b_j|<1/2$. Equation (4) has numerator $2c+R(y)(y-7/10)/2$. Direct rational comparisons give

| $y$ | mean first entry | absolute slow expectation |
|---|---:|---:|
| $3/5$ | $(0.715,0.716)$ | $(0.025,0.026)$ |
| $7/10$ | $(0.690,0.691)$ | $(0,10^{-10})$ |
| $4/5$ | $(0.661,0.662)$ | $(0.020,0.021)$ |

To certify the slow mode at this specific size, compare the symmetric transform of $-L$ by the square root of the lumped equilibrium weights with the direct sum of the rate-$1/4$ two-state exchange block and $\operatorname{diag}(1,2,3)$. The low-high off-diagonal entries have magnitudes at most $r_j\sqrt{\rho h_j}$, and the added diagonal escape rates on the two low states are at most $\rho\sum_j r_j h_j$. By (3), $2|u-1/4|\le\rho\sum_j r_j h_j$ here. The absolute row sums of the perturbation are bounded by
$6\sqrt\rho+12\rho<1/8$. The eigenvalue perturbation bound for real symmetric matrices isolates the exact $\lambda=1/2$ as claimed.

Thus the middle preparation enters earlier than the coolest and ends closer. The hottest enters earlier than the middle yet ends farther away. The near cancellation at $7/10$ in this table is not exact. Section 4 separately proves exact cancellation by finite-size interpolation. The small initial target mass cannot be silently discarded. For example at $N=12$ the first two means in (2) have the opposite order from this table.

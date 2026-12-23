# A finite program for sensing the variance of bosonic phase diffusion

## 1. Answer

Let $E>0$, $\gamma>0$ be finite. Write $G_{ij}=\exp[-\gamma(i-j)^2/2]$, $\dot G_{ij}=-(i-j)^2G_{ij}/2$ on nonnegative integers. A dot means the derivative in the variance $\gamma$. For a probability vector $p$, let $P=\operatorname{diag}p$. Define $J(p)$ as the symmetric logarithmic derivative (SLD) Fisher information of

$$
R=P^{1/2}G P^{1/2},\qquad D=\dot R=P^{1/2}\dot G P^{1/2}
$$

with $p$ held fixed. In particular the single-mode probe $\sum_n\sqrt{p_n}|n\rangle$ realizes it without any ancilla.

**Theorem.** For every positive integer $r$, the optimal output information divided by $r$ equals

$$
\mathcal J_E(\gamma)=\max_{\sum n p_n\le E}J(p)=J_d(E)
$$

for every sufficiently large **finite** $d$. Here $J_d(E)$ restricts $p$ to $0,\ldots,d-1$. Section 6 gives a terminating sufficient cutoff test. The finite program is

$$
\begin{aligned}
\text{maximize}\quad &2\operatorname{Tr}(\dot G_d Y)-\operatorname{Tr}(G_d Z)\\
\text{subject to}\quad &
\begin{pmatrix} P&Y\\Y&Z\end{pmatrix}\succeq0,\quad P=\operatorname{diag}(p),\quad
\sum_{i=0}^{d-1}p_i=1,\quad \sum_{i=0}^{d-1} i p_i\le E .
\end{aligned}
$$

The subscript $d$ on $G$ means a leading block, and $Y,Z$ are real symmetric. There is no benefit from adaptive or collective probing, or even from redistributing the average energy across independent probes. Section 7 gives a certified approximation procedure that can use much smaller cutoffs. This is a pointwise statement about the QFI in the question. Each probe in this product strategy is a constant design with its energy bound valid at **all** variances. No unknown parameter is supplied to a control. As usual, a single design simultaneously optimal at every parameter is not asserted.

Finite dephasing probes, their population concavity and the per-level vector optimization have precedents in [Ratini, Carretta and Albarelli, §III](https://arxiv.org/abs/2610.32724). Here the number spectrum is unbounded, only the average energy over the experiment is constrained, and the proof must control adaptive strategies and justify a finite cutoff. See the [comparison](review.md).

## 2. Regularity, the SLD and a finite program

Use Haar probability $d\theta/(2\pi)$ on $[-\pi,\pi)$, abbreviated by $dm$. The phase density and its score are

$$
f(\theta)=1+2\sum_{j\ge1} e^{-\gamma j^2/2}\cos(j\theta)
=\sqrt{2\pi/\gamma}\sum_{k\in\mathbb Z}e^{-(\theta+2\pi k)^2/(2\gamma)},
\qquad s(\theta)=\dot f(\theta)/f(\theta).
$$

The equality follows by taking Fourier coefficients of the periodized normal law. Thus $f$ is bounded away from zero. Its derivative is bounded, uniformly locally in $\gamma>0$. Fix any computable upper bound $M\ge\|s\|_\infty$, for example

$$
M=\frac{q(1+q)}{(1-q)^3}\sqrt{\frac{\gamma}{2\pi}}\, e^{\pi^2/(2\gamma)},\qquad q=e^{-\gamma/2}.
$$

Indeed $\sum j^2 q^{j^2}\le\sum j^2 q^j$ and one Gaussian summand gives the lower bound. Phase multiplication by $e^{in\theta}$ on $|n\rangle$, averaged with $f\,dm$, realizes the channel. For a fixed control strategy, conditioning on all phase draws leaves parameter-independent operations. Hence at stages following $j$ draws a state $T$ and its derivative $H$ satisfy $-jMT\preceq H\preceq jMT$. Differentiation holds in trace norm by the product density representation. No differentiability of the feedback decision as a function of an observed outcome is needed.

Here are the information identities used throughout. For self-adjoint trace-class data with $T\ge0$ and $-cT\preceq H\preceq cT$, the support SLD $L$ can be taken bounded by $c$ in operator norm and zero on the kernel. Indeed

$$
L=2\int_0^\infty e^{-tT}H e^{-tT}\,dt
$$

exists weakly by comparison of the forms with $2c e^{-tT}T e^{-tT}$, whose integral is $c$ times the support projection. The Lyapunov equation $TL+LT=2H$ follows by integration or in an eigenbasis. In a real basis real data give a real $L$. Completing the square gives

$$
F(T,H)=\operatorname{Tr}TL^2
=\sup_{X=X^*,\ \mathrm{bounded}}\{2\operatorname{Tr}HX-\operatorname{Tr}TX^2\}.
\tag{1}
$$

Indeed the missing term is $\operatorname{Tr}T(L-X)^2$. This proves contraction under fixed channels by the unital adjoint Schwarz inequality. Also, if $\Psi$ purifies $T$ and the reduction of $|U\rangle\langle\Psi|+|\Psi\rangle\langle U|$ is $H$, then $F\le4\|U\|^2$ by (1) and Cauchy-Schwarz. Equality holds for $U=(L\otimes I)\Psi/2$. Only the value and tangent at one point are used.

For $R,D$ the bound is $c=M$. Call the first $d$ levels the head. On this subspace set $Y=P^{1/2} X P^{1/2}$ in (1). A real symmetric $X$ suffices. The block constraint in §1 forces zero rows and columns of $Y$ on $\ker P$ and is then equivalent to $Z\succeq YP^+Y$ by the Schur complement on the support. Conversely choose $X=P^{+1/2}YP^{+1/2}$ there and zero elsewhere, with $P^{+1/2}$ the square root of the pseudoinverse. This realizes the least penalty, since $G_d$ is positive. Couplings of $X$ into the zero rows can only increase the penalty. This proves the program including the faces of the simplex. Here and below a pure number superposition has amplitudes given by the square roots of the probabilities. It also proves concavity in $p$ on a finite head by mixing feasible triples.

## 3. An upper bound that composes under feedback

Choose real unit vectors $v_n$ with Gram $G$ in a real Hilbert space $\mathcal K$ that they span densely. On their finite linear combinations the form with matrix $\dot G$ is represented by a bounded real self-adjoint operator $S$ with $\|S\|\le M$. In fact the quadratic forms of $G$ and $\dot G$ are the squared modulus of a trigonometric polynomial integrated against $f$ and $sf$ respectively. The positive minimum of $f$ gives linear independence on every finite head. Use complexification for quantum vectors.

For a bounded real $W$ on $\mathcal K$ such that $W+W^*=S$, set
$c_n(W)=4\|Wv_n\|^2$.
Define the channel isometry $V|n\rangle=|n\rangle v_n$ and a tangent $B|n\rangle=|n\rangle Wv_n$. Inserting $B$ on either side of the purification in place of $V$ and adding gives the channel derivative after tracing the environment, since the Gram derivative is $\dot G$. The identity holds on matrix units, then by trace-norm continuity with any memory. Crucially,

$$
V^* B=0 .
\tag{2}
$$

The off-diagonal entries vanish on the number register, and each diagonal entry is real and equal to $\dot G_{nn}/2=0$.

For the current joint input $T$ with derivative $H$ take $\Psi,U$ attaining equality in the purification bound of §2. The output tangent at $V\Psi$ is represented by $VU+B\Psi$, with identities on all other registers understood. Its two summands are orthogonal by (2). If $p_n$ is the current input number law, then

$$
F_{\rm out}\le F_{\rm in}+\sum_n p_n c_n(W).
\tag{3}
$$

This includes parameter dependence already present in the input. In particular $J(p)\le\sum p_n c_n(W)$.

The argument also covers retained classical records. For a discrete record apply (1)–(3) to the subnormalized diagonal blocks and sum. For a continuous history use the law of that history at the evaluation point as reference measure. The phase density bounds give absolute continuity and the same order bounds on the operator-valued densities and their derivatives almost everywhere. Indeed a null event at this point is null under almost every conditional phase path, and the path likelihood ratios and their derivatives are locally bounded for each finite number of uses. Conditional quantum states can equivalently be treated as trace-class densities on the history space. Formula (1) integrates over the history, with measurable optimizing field from the integral formula for $L$. The vector argument for (3) applies pointwise, for instance with the canonical purification by the positive square root. Fixed instruments between calls contract the integrated (1) by the same adjoint Schwarz inequality on bounded observable fields. Keeping subnormalized derivatives includes the classical score.

Consequently a single $W$ with $c_n(W)\le u+v n$ for all $n$, $v\ge0$, bounds the output QFI by $r(u+vE)$. The calculation uses only the total **average** cost at the evaluation point, even when an individual branch or use has a much larger cost.

## 4. Finite-head certificates with logarithmic norm

Let $\mathcal K_d=\operatorname{span}_{i<d}v_i$, and $S_d$ be the orthogonal compression of $S$ there. For a head law $p$,

$$
J(p)=\min_{W_d+W_d^*=S_d}\sum_{i<d} p_i c_i(W_d)
\tag{4}
$$

where one may impose the additional convex constraint $\|W_d\|\le M(1+\lceil\log_2 d\rceil)$ and use real operators throughout.

First take $p_i>0$ throughout the head. The lower bound on the right side follows from (3) for the finite head. For equality, write $L$ for the real SLD of $R,D$. Define

$$
W_d v_i=\frac{1}{2\sqrt{p_i}}\sum_{j<d} L_{ij}\sqrt{p_j}\,v_j .
$$

These vectors define an operator on the basis. Taking the two cross inner products against $v_k$ and multiplying by $\sqrt{p_i p_k}$ gives $(LR+RL)_{ik}/2=D_{ik}$, as required. This choice realizes the equality tangent of §2.

To control the norm of the minimizer, diagonalize $T_p=\sum p_i v_i v_i^*$ on the head. Write its strictly positive eigenvalues in increasing order $\tau_i$. The cost divided by four is $\operatorname{Tr}W_d T_p W_d^*$. Minimizing each pair of entries with prescribed sum and fixing the diagonal gives the unique minimizer in these coordinates,

$$
(W_d)_{ij}=\frac{\tau_i}{\tau_i+\tau_j}(S_d)_{ij}.
\tag{5}
$$

For clarity, the two-entry cost is $\tau_j w_{ij}^2+\tau_i w_{ji}^2$. Each row of the multiplier in (5) decreases from left to right. It is the integral, over thresholds in $[0,1]$, of masks selecting a prefix in each row. Each prefix decomposes into aligned dyadic intervals, with at most one of each length per row. At any given length, the rectangles retained from $S_d$ have disjoint row sets and disjoint column sets when grouped by interval. The norm of this direct sum is at most $\|S_d\|$ since each block is a row and column restriction. Summing over at most $1+\lceil\log_2 d\rceil$ lengths and integrating gives the claimed bound, independent of the smallest weight. This argument includes a prefix consisting of the whole row.

For arbitrary head probabilities use continuity. On the right the norm-constrained minimum is over a fixed compact set. On the left (1) can be restricted to $\|X\|\le M$, and $R,D$ are continuous. Approximation by strictly positive weights proves (4) everywhere. No division at a zero weight is needed.

The convex minimax theorem (Sion's theorem) on the compact convex norm-constrained slice of (4) and the compact convex energy-constrained simplex now gives a single $W_d$ with
$\max_p\sum_{i<d}p_i c_i(W_d)=J_d(E)$.
The payoff is linear in $p$ and convex continuous in $W_d$. Finite linear programming duality yields numbers $u,v$ with

$$
c_i(W_d)\le u+v i\quad(0\le i<d),\qquad v\ge0,\qquad u+vE=J_d(E).
\tag{6}
$$

In particular $u\ge0$ from $i=0$. The line bounds $J(p)$ on **every** head law by (4), even one with energy above $E$.

## 5. A strict price for energy

Set $I=\int f s^2\,dm$, the Fisher information in one exact random phase draw. A finite energy budget entails a strictly positive deficit. Define

$$
\Delta=\tfrac14\iint f(\theta)f(\phi)
(s(\theta)-s(\phi))^2(1-E|\theta-\phi|)_+^2\,dm(\theta)\,dm(\phi).
$$

This uses ordinary coordinate distance in the chosen interval. For any feasible $p$ write $\psi_\theta=\sum \sqrt{p_n}e^{in\theta}|n\rangle$ and let $L$ be the SLD for $R,D$. Then

$$
I-J(p)=\int f(\theta)\|(L-s(\theta))\psi_\theta\|^2\,dm(\theta).
$$

Expand the square and use $\operatorname{Tr}DL=J(p)$. By self-adjointness, $|s(\theta)-s(\phi)|\,|\langle\psi_\theta,\psi_\phi\rangle|$ is bounded by the sum of the two residual norms. Also the overlap is at least $(1-E|\theta-\phi|)_+$ by $|e^{ix}-1|\le |x|$. Squaring and integrating thus gives $J(p)\le I-\Delta$. The score is continuous and nonconstant. A constant score would have to vanish by normalization, whereas the first Fourier coefficient has nonzero derivative. There are therefore arbitrarily close interior pairs with different scores, giving $\Delta>0$.

Choose a positive integer $k$ with $k/2>E$ and
$I_k>I-\Delta/2$, where

$$
f_k(\theta)=1+2\sum_{j=1}^k (1-j/(k+1)) e^{-\gamma j^2/2}\cos(j\theta),
\qquad I_k=\int (\dot f_k)^2/f_k\,dm.
$$

This is a genuine finite probe with the uniform number law on $0,\ldots,k$ and a phase measurement with density $|z_\phi\rangle\langle z_\phi|$ relative to $dm$, $z_\phi=\sum_{n=0}^k e^{in\phi}|n\rangle$. Squaring the normalized geometric sum and averaging the phase gives the displayed Fejér mean, as in the strategy of [Huang, Lami and Wilde, §VI A](https://arxiv.org/abs/2402.05793). It is bounded below by $\min f$. Both $f_k$ and $\dot f_k$ converge uniformly to their full series by absolute summability, so $I_k\to I$. This proves existence of $k$.

Whenever $d>k$, (6) bounds this experiment at energy $k/2$. Hence

$$
v(k/2-E)\ge I_k-J_d(E)>\Delta/2,\qquad v>\Delta/k .
\tag{7}
$$

## 6. Closing the infinite tail

Pick $d=2^\ell>k$ large enough that

$$
4M^2(\ell+5/2)^2<d\,\Delta/k .
\tag{8}
$$

On $\mathcal K_d\oplus\mathcal K_d^\perp$ extend the head operator in (6) by

$$
W=\begin{pmatrix} W_d & S_{12}\\ 0 & S_{22}/2\end{pmatrix},
$$

where the subscripts are the blocks of $S$ in this decomposition. Then $W+W^*=S$ and $Wv_i=W_dv_i$ on the head. Its norm is at most $M(\ell+5/2)$ by the triangle inequality. **No orthogonality of the tail vectors to the head is required.** For $n\ge d$ the bound $c_n(W)\le4\|W\|^2$ is strictly smaller than $v n$ by (7)–(8). Thus (6) is valid on the entire infinite alphabet.

Apply §3. Every $r$-use output has QFI at most $rJ_d(E)$. Conversely use an optimizing head probe independently on each call and keep the product outputs. The sum of the individual SLDs is a product-state SLD and its cross terms have zero expectation, so this attains $rJ_d(E)$. The maximum on the finite head exists by §4. This proves the theorem for each $r$, hence for the limsup. In fact a one-use maximizing law must use the full mean budget and have no weight on $n\ge d$, since the tail inequality is strict and $v>0$.

## 7. Effective error control

For computable positive $E,\gamma$, lower and upper enclosures for the cutoff tests can be found by elementary interval arithmetic. For example, after frequency $m$ use the tails of $2\sum_{j>m}q^j$ and $\sum_{j>m} j^2 q^j$ for $f,\dot f$. The latter is obtained by applying $(q\,d/dq)^2$ to $q^{m+1}/(1-q)$. Use the explicit positive lower bound of §2 for the denominators. Subdividing the compact integration intervals into boxes with interval bounds for the truncated trigonometric polynomials gives convergent enclosures for $\Delta,I,I_k$ by uniform continuity as the boxes and tails shrink. First find a positive lower bound on $\Delta$. Search for $k$ by increasing precision and the set of candidates together, testing only strict inequalities. Then (8) terminates by exponential growth. This sufficient cutoff may be very conservative.

A smaller finite calculation with an explicit error is often preferable. For **any** $d$ and grid denominator $b\ge1$, take the largest $J(q')$ on head laws with weights multiples of $1/b$ and mean at most $E$. Calling this value $L_{d,b}$, one has

$$
0\le \mathcal J_E-L_{d,b}\le
6M^2\sqrt{\min(1,2[E/d+(d-1)/b])}.
\tag{9}
$$

Indeed round each of $p_1,\ldots,p_{d-1}$ down, sending the remainder and the tail to zero photons. The relocated mass is at most $E/d+(d-1)/b$. The two probe vectors have overlap at least one minus this mass and their projectors differ in trace norm by at most twice the square root in (9). Phase mixing and its derivative enlarge this trace norm by factors at most $1$ and $M$ respectively. Applying (1) in both directions on the common ball $\|X\|\le M$ gives the multiplier $3M^2$ on the trace norm. With a continuous head optimum instead of a grid, omit $(d-1)/b$. With the exact cutoff, one can omit $E/d$.

For rational $E$ the grid feasibility tests are exact. For a supplied computable real $E$, use a rational lower budget $0<E_-<E$ with certified $1-E_-/E\le\epsilon$. First mix the law with vacuum by the fraction $1-E_-/E$ and add $\epsilon$ inside the square brackets of (9). This avoids an equality oracle. On each nonempty support the Lyapunov equation is nonsingular because $G_d$ is strictly positive. Interval linear solution to any desired absolute accuracy is possible, for instance by determinants with precision increased until zero is excluded from the denominator. Include these finite evaluation errors in the final interval. Taking $d$ large and then $b$ sufficiently large gives any requested absolute precision.

A separate finite-head upper certificate is useful for checking calculations. For any real $H$ with $H+H^T=2\dot G_d$, the block matrix with diagonal blocks $HG_d^{-1}H^T,G_d$ and off-diagonal blocks $-H,-H^T$ is positive. Pairing it with the program constraint shows that the objective is at most $\sum_i p_i (HG_d^{-1}H^T)_{ii}$. An affine majorant of this diagonal with nonnegative slope gives an upper bound at energy $E$. For a head below the sufficient cutoff add the continuous-head error from (9).

## 8. An exact example on the full infinite alphabet

As a separate test of the tail issue, for $q=e^{-\gamma/2}\le1/32$ and $0<E\le1/8$ the answer is exactly

$$
\mathcal J_E(\gamma)=\frac{q^2 E(1-E)}{1-q^2}.
$$

Here only zero and one photons are needed. Indeed put $a=1-E,b=E$ and use the law $(a,b)$. The two-by-two output has diagonal $a,b$ and off-diagonal $q\sqrt{ab}$. Direct substitution gives SLD

$$
L=\frac1{1-q^2}\begin{pmatrix}q^2 b&-q\sqrt{ab}\\-q\sqrt{ab}&q^2 a\end{pmatrix}
$$

and the value above. For the converse, work on **any** finite head of size $d\ge2$ and use the last certificate of §7. Write $A=G_2$ for the first two levels, and set

$$
H_{hh}=\begin{pmatrix}0&-qb\\-qa&0\end{pmatrix},\quad
H_{hn}=H_{hh} A^{-1} G_{hn},\quad H_{nh}=2\dot G_{nh}-H_{hn}^T \quad(n\ge2)
$$

where $h=\{0,1\}$. On pairs with both indices at least two take $H_{ij}=2\dot G_{ij}$ for $i>j$ and zero otherwise. This gives $H+H^T=2\dot G_d$. The first two rows of $H$ are $H_{hh}A^{-1}$ times the first two rows of $G_d$. Hence the first two diagonal costs of $HG_d^{-1}H^T$ are exactly $q^2 b^2/(1-q^2)$ and $q^2 a^2/(1-q^2)$. The line through these is

$$
\ell(n)=q^2[E^2+(1-2E)n]/(1-q^2).
$$

The remaining rows each have Euclidean norm at most
$\sum_{j\ge1} j^2 q^{j^2}+q(q+q^4)/(1-q)$.
The first term bounds the strict lower part of $2\dot G_d$ in that row. The correction is bounded using $\|H_{hh}\|\le q$, $\|A^{-1}\|=1/(1-q)$ and $\|G_{hn}\|\le q+q^4$. Since $G_d\succeq(1-2q/(1-q))I$ by row sums, each remaining diagonal cost divided by $q^2$ is at most

$$
\frac{\left[(1+q)/(1-q)^3+(q+q^4)/(1-q)\right]^2}{1-2q/(1-q)}
\ \le\ \frac{1296836434926180225}{891469187615031296}
\ <\ \frac32 .
$$

The numerator is increasing and the positive denominator decreasing up to $1/32$. For $n\ge2$, $\ell(n)\ge 3q^2/2$. The line at $E$ therefore proves the desired upper bound for every finite head and hence by §6 for the adaptive problem. These sufficient parameter ranges are not claimed sharp.

## 9. Measurements without foreknowledge of the variance

At a nominal parameter, measuring the spectral projections of the finite output SLD attains $J(p)$. Indeed each derivative of an outcome probability equals that probability times the corresponding eigenvalue. One may restrict this measurement to the occupied head subspace, where all nonzero projections have positive probability. The QFI supremum in §1 is pointwise. The following **single sequence** of strategies and measurements, designed without the true parameter, also attains the information rate at every $\gamma>0$.

Take $m=\lfloor\sqrt r\rfloor$ pilot calls using $\sqrt{1-t}|0\rangle+\sqrt t|1\rangle$ for a fixed known $0<t<\min(E,1)$. Measure in the plus/minus basis. The sample mean of the signs estimates $2\sqrt{t(1-t)}e^{-\gamma/2}$. Divide by the known prefactor, clip to $[1/(r+2),1-1/(r+2)]$ and take minus twice the log. This gives a consistent estimate $\widehat\gamma$ at each fixed variance.

Prepare a countable library of finite probe and measurement pairs. Take finite Fock superpositions with positive rational probabilities on their chosen supports and mean strictly below $E$, and real orthonormal projective measurements from a countable dense family on each support, for example orthonormalized nonsingular rational bases. Include the vacuum measurement. This library uses only the known budget. Its supremum of classical Fisher informations $I_j(\gamma)$ is $\mathcal J_E(\gamma)$ at each point. To see this, take a finite optimal probe and a real SLD eigenbasis. Except for vacuum, the mean can be made strictly smaller by shifting arbitrarily little weight to the lowest occupied level when the law is nonconstant. Then approximate on the same support by rational probabilities and approximate the basis. Outcome probabilities at that support stay positive, so information is continuous there. A singleton law only gives zero information. Strict-budget rational laws can also be enumerated with certified lower approximations to a computable $E$.

Select a pair among the first $r$ library entries with information at $\widehat\gamma$ within $1/r$ of their best. Use it separately on every remaining call. The finite comparisons can be made to sufficient absolute accuracy, avoiding tie decisions about real numbers. To check consistency of this selection even for growing supports, fix any compact parameter interval in $(0,\infty)$ containing the true value in its interior. There are common bounds $M_1,M_2$ for $|\dot f|/f,|\ddot f|/f$ there. Every fixed outcome probability $a$ is an integral of $f$ against a parameter-independent nonnegative response. Thus $|\dot a|\le M_1 a$ and $|\ddot a|\le M_2 a$. Differentiating $\sum \dot a^2/a$ shows that **all** library information functions are Lipschitz there with constant at most $2M_1 M_2+M_1^3$. The true information of the selected pair is therefore within $1/r+2(2M_1 M_2+M_1^3)|\widehat\gamma-\gamma|$ of the best of the first $r$ whenever the pilot estimate lies in this interval. It converges in probability and in mean to the optimum, using the uniform bound at the true parameter.

The full classical record has Fisher information equal to the pilot information plus $(r-m)$ times the expected selected one-call information, by the zero conditional mean of the second-stage score. The pilot fraction vanishes. Every conditional probe costs at most $E$, uniformly on all of $(0,\infty)$. This establishes measurement attainability for the Fisher-information objective without assuming parameter-aware controls. It makes no claim of an exactly efficient unbiased finite-sample estimator.

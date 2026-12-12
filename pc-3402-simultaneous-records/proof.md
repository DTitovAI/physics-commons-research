# Simultaneous local and collective quantum records with uniform feedback bounds

Denis Titov (DTitovAI), Independent researcher · 13 December 2026 · With OpenAI Codex

[PC-3402](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3402) · [Estimates](estimates.md) · [Sharpness](obstruction.md) · [Background and limits](README.md)

## 1. The class and the observation convention

We give a solution for a specified reset-stabilized class. The local measurement, the interaction and the collective measurement operate **at the same time**. The interaction need not commute with observation. My [earlier result, issue 276](https://github.com/DTitovAI/physics-commons-research/blob/8c4b5a2e923441e190646bcd6701f4def1493962/pc-3402/proof.md) used separate experiments, a diagonal interaction and no replacement reservoir. The long-time threshold here depends on stabilization. The two statements concern different models.

Use qubits, the usual Pauli matrices $X,Y,Z$ with eigenvalues $\pm1$, and $S_a=\sum_{i=1}^M a_i$ for a single-site observable $a$. Write $\langle a\rangle_\rho=\operatorname{tr}(\rho a)$. For Hermitian $L$ use
$$
 \mathcal D_L(\rho)=-[L,[L,\rho]]/2,\qquad
 \mathcal H_L(\rho)=\{L,\rho\}-2\langle L\rangle_\rho\rho .
$$
All Brownian motions in the innovation representation are independent standard real motions. All stochastic differentials are Itô except for the explicitly marked common rotations, which are Stratonovich. Equivalently add the Itô drift $\mathcal D_{S_R}$ for the rotation on the full system, and $\mathcal D_R$ on one site. The rotation record $B$ is observed. It can be implemented with the anti-Hermitian channel $-iS_R$, which has zero signal drift. One can also set $R=0$ and omit $B$. The additional Hermitian collective channel below carries actual information.

Let $r$ be a faithful qubit state. Fix $0<\delta<\lambda_{\min}(r)$, $H\ge1$. Use $|J|,\|R\|_{\rm op}\le H$ and $0\le s=s_M\le s_{\max}<\infty$. Controls consist of a Hermitian field $h(t,x,m)$ and a real strength $l(t,x)$, measurable in time and uniformly Lipschitz in their state arguments, with $\|h\|_{\rm op},|l|\le H$. Require $l(t,x)=0$ when $\lambda_{\min}(x)\le\delta$. A clipped ramp in $\lambda_{\min}$ can be constant and positive near $r$. The actuator uses a classical state estimate $x$ defined below. All coefficients are prescribed without knowing the true many-body state. Put
$$
 H_1(t,x,m)=h(t,x,m)+J(\langle Y\rangle_m Z+\langle Z\rangle_m Y),
$$
$$
 b(t,x,m)=-i[H_1(t,x,m),x]+\mathcal D_{l(t,x)Z}(x),
 \qquad \sigma(t,x)=\mathcal H_{l(t,x)Z}(x).
$$
Take a common bound $L\ge1$ on the Lipschitz constants of $b,\sigma$ using Hilbert–Schmidt norm and the sum metric on pairs. Let $L_0=\log(1/\delta)$ and
$$
 C_0=1200 H^2+32 H L_0.
$$
A sufficient, deliberately conservative choice of the unobserved single-site replacement rate is
$$
 \kappa>C_0,\qquad 2\kappa>5L+L^2+1. \tag{1}
$$

Start with a permutation-invariant density matrix $\Gamma_0$ on $M$ sites, and $x_i(0)=r$. The interacting state $\Gamma$ is conditioned on all records, $\Gamma_i$ is its one-site marginal, and $\bar x=M^{-1}\sum_i x_i$. Set $l_i=l(t,x_i)$ and
$$
 H_M=\sum_i h(t,x_i,\bar x)_i+\frac{J}{2M}\{S_Y,S_Z\}.
$$
For $T_i\Gamma=I_i/2\otimes\Gamma_{-i}$ (factors in their original order), the full filter is
$$
\begin{aligned}
 d\Gamma={}&\left(-i[H_M,\Gamma]+\kappa\sum_i(T_i\Gamma-\Gamma)+
 \sum_i\mathcal D_{l_i Z_i}(\Gamma)+\mathcal D_{sS_Z}(\Gamma)\right)dt\\
 &+\sum_i\mathcal H_{l_i Z_i}(\Gamma)dW_i+
 \mathcal H_{sS_Z}(\Gamma)dW^0-i[S_R,\Gamma]\circ dB .
\end{aligned} \tag{2}
$$
The local and informative shared records are respectively
$$
 dU_i=2l_i\langle Z\rangle_{\Gamma_i}\,dt+dW_i,\qquad
 dU^0=2s\langle S_Z\rangle_\Gamma\,dt+dW^0.
$$
The implementable controllers, initialized as above, solve
$$
 dx_i=[b(t,x_i,\bar x)+\kappa(I/2-x_i)]dt+
 \sigma(t,x_i)(dU_i-2l_i\langle Z\rangle_{x_i}dt)-i[R,x_i]\circ dB. \tag{3}
$$
They ignore $U^0$. This is a restriction of the policy class. The use of the same local **records** as in (2) matters for the entropy estimate.

## 2. Limiting filter

On the innovation coupling let $q_i(0)=r$ and
$$
 dq_i=[b(t,q_i,m)+\kappa(I/2-q_i)]dt+
 \sigma(t,q_i)dW_i-i[R,q_i]\circ dB,\quad
 m_t=\mathbb E[q_i(t)\mid B_{[0,t]}]. \tag{4}
$$
These copies use the same local **innovations** as the interacting filter. They are conditionally i.i.d. given $B$. Write $\pi_t$ for their conditional law. The limiting shared estimate for one site is the barycenter $m_t=\int x\,d\pi_t(x)$. The following weak stochastic equation specifies the filter even when the barycenter alone is not closed. For a smooth real test $F$ on Hermitian matrices, put $G(x)=-i[R,x]$ and $b_\kappa=b+\kappa(I/2-x)$. Then
$$
\begin{aligned}
 d\pi_t F={}&\pi_t\left(DF[b_\kappa(t,x,m_t)+\mathcal D_R(x)]
 +\tfrac12 D^2 F[\sigma,\sigma]+\tfrac12 D^2 F[G,G]\right)dt
 +\pi_t(DF[G])\,dB,\qquad \pi_0=\delta_r.
\end{aligned} \tag{5}
$$
This follows by conditional expectation in Itô's formula. In particular, when $s_M\to0$, the extra informative channel disappears from the fixed-marginal limit established below, even though its total signal can be large. No tightness of the unscaled $U^0$ process is asserted.

The finite equations are well posed. Localize the finite-dimensional Lipschitz coefficients and use trace preservation. For (3),(4), the Hilbert–Schmidt squared distance from $I/2$ is unchanged by Hamiltonians and common rotations. Beyond the sphere $\lambda_{\min}(x)=\delta$ the local noise and its record correction vanish, and reset is strictly inward. Applying Itô to the squared positive part of the excess squared distance (or a smooth approximation) proves invariance, also for (3) with the record drift mismatch. For (2), a linear unnormalized representation with the given records ensures positivity, as detailed in [the estimates](estimates.md). These facts exclude explosion. For (4) one can rotate away $B$, fix a tentative conditional mean, and iterate the conditional expectation map. The synchronous mean-square difference is bounded on each finite horizon by a constant times the integrated squared difference of the tentative means, by Lipschitz continuity, Itô and Gronwall. Iteration gives the factorial bound and uniqueness. The same argument for two solutions of (4) driven by matching innovations gives exponential mean-square contraction with identical policies, since conditional Jensen bounds the mean difference by the state difference and $2\kappa>4L+L^2$. This stability uses the physical reset assumption.

## 3. Quantitative statement

Let $\mathcal G_t$ be the sigma field generated by the two shared records $B,U^0$ up to time $t$. Take $1\le k\le M$, $D_0=D(\Gamma_0\|r^{\otimes M})$ with natural-log quantum relative entropy, and
$$
 \lambda=\min(\kappa-C_0,2\kappa),\qquad
 \alpha=2\kappa-5L-L^2-1,
$$
$$
 d_*=\frac{49D_0+48}{M}+
 \frac{C_0+6\kappa}{\lambda M}+
 \frac{(17/4+2L_0)s^2}{\lambda},\qquad
 p_*=\frac{2L/M+128H^4d_*}{\alpha}.
$$
Let $\Gamma^{(k)}$ denote the first $k$ sites and $\|\cdot\|_1$ the trace norm. Uniformly over the policy class and all deterministic $t\ge0$,
$$
 \mathbb E\|\Gamma^{(k)}-q_1\otimes\cdots\otimes q_k\|_1
 \le E_k:=\sqrt{2M d_*/\lfloor M/k\rfloor}+k\sqrt{2p_*}, \tag{6}
$$
$$
 \mathbb E\|\mathbb E[\Gamma^{(k)}\mid\mathcal G_t]-m_t^{\otimes k}\|_1
 \le E_k+k\sqrt{2/M}+k(k-1)/M. \tag{7}
$$
Equation (7) conditions on the actual shared records. In particular this is a supremum of expectations, with no expectation of a path supremum. The bounds are proved in [estimates.md](estimates.md).

For permutation-invariant states with $\Gamma_0^{(2)}\to r^{\otimes2}$ in trace norm, $D_0/M\to0$ by [Guo, Lemma 4.5 and Appendix C](https://arxiv.org/pdf/2606.29557v3). A direct qubit verification is also given in [estimates.md](estimates.md). Thus for fixed $k$ both errors vanish whenever $s_M\to0$. With product input they are $O_k(M^{-1/2}+s_M)$, including all-time $O_k(M^{-1/2})$ at the collective normalization $S_Z/\sqrt M$. For bounded strengths this vanishing condition is **sharp for a guarantee over the class**. If it fails, a fixed member with nonzero interaction and both types of informative measurement has a persistent two-site obstruction along a subsequence, even for a shared-record-dependent product chosen freely. See [obstruction.md](obstruction.md). Individual initial states and controls can do better.

## 4. Policy transfer

For example let a running or terminal cost be any bounded function of a $k$-site conditional state, $x_1,\ldots,x_k$ and $\bar x$, Lipschitz with constant $L_c$ in the sum of trace norms. The limiting cost uses the product in (6), $q_1,\ldots,q_k$ and $m$. Actions obtained by Lipschitz functions of these arguments can be included via composition. Integrate against any deterministic probability measure on time, including a point mass, a normalized finite horizon or a normalized discount law. The uniform cost error is bounded by
$$
 \Delta=L_c\left(E_k+k\sqrt{2p_*}+2\sqrt{p_*+1/M}\right).
$$
Indeed the state estimate is (6) and the last two terms follow from (13) in [estimates.md](estimates.md) and $\|A\|_1\le\sqrt2\|A\|_{\rm HS}$ for qubit matrices. The same bound on limsup average costs follows from uniform finite-horizon bounds. For minimization, an $\varepsilon$-optimal limiting policy incurs at most $\varepsilon+2\Delta$ regret in the finite system, relative to the same policy class, by applying the cost comparison twice.

These are sufficient hypotheses and a sharp class-wide scaling statement. The model excludes vanishing reset rates, general non-Markovian feedback and arbitrary collective observables. No comparison to unrestricted quantum control is intended.

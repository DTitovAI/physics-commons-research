# What information survives a finite bin? An exact stabilization threshold and rate

Denis Titov · Independent researcher · [PC-3403](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3403)

## 1. Question and result

Can a positive maximum period be guaranteed by measurement strength, feedback gain and nominal continuous-time contraction rate alone? Under the stated generality the answer is **no**, even allowing the digital controller to redesign the command throughout every interval. The detector outputs in this example have a known deterministic time dependence. This is important. The question imposes no bandwidth limit, time invariance of the individual output channels, or control over acquisition hardware. The unconditional measurement generator here is constant.

We give the exact answer for a class of four-dimensional plants. The target is a fixed subspace, the error is the population outside it and the actuator has maximum reset rate $k>0$. Total measurement strength is $\kappa>0$. There are two integrated real detectors. For a deterministic unit vector $b(t)$ in the plane and fixed bin width $h>0$, set
$$
 b_j=h^{-1}\int_{jh}^{(j+1)h} b(s)\,ds,\qquad
 A_m=2\kappa h\sum_{j=0}^{m-1}|b_j|^2 .
$$
For the full record the corresponding budget at time $t$ is $2\kappa t$.

**Theorem.** A single feedback law works for every such $b$ with access to the appropriate posterior.

1. With the full record it exponentially stabilizes the target from all joint initial states, including correlated ones. Section 4 gives a contraction with prefactor one for an explicit continuous Lyapunov function.
2. For integrated records it is possible to stabilize from all initial states in mean if and only if $A_m\longrightarrow\infty$. The law uses an exact instrument and a held command. It also gives almost sure convergence of the binned error in this case.
3. The best uniform mean-error exponent at bin boundaries, over even randomized, arbitrarily interpolated causal commands for this actuator, is
$$
 \boxed{\quad \min\{ k,\ \liminf_{m\to\infty} A_m/(mh)\}\quad}. \tag{1}
$$
Here the exponent of a law is the liminf of $-t^{-1}\log\sup_{\rho_0}\mathbb E_{\rho_0} p_t$, where $p_t$ is target leakage, the initial state is known, and $t=mh$. For the full record it is $\min(k,2\kappa)$. This does not require a pure exponential bound at the endpoint.

4. For $b(t)=(\cos\Omega t,\sin\Omega t)$ the second term in (1) is $2\kappa\,\mathrm{sinc}^2(\Omega h/2)$, with $\mathrm{sinc}(x)=\sin(x)/x$ and value one at zero. Every fixed $h$ can be made completely blind at unchanged nominal performance. With a known bandwidth bound one gets explicit safe periods and rate losses. There is even one smooth detector, with unbounded instantaneous frequency, for which every fixed positive sampling period fails asymptotic stabilization.

The detuned hold in [#511](https://github.com/OpenRSI-Foundation/physics-commons/issues/511) admits compensation. Here the failure persists with exact drift knowledge and unrestricted interpolation of the allowed commands. Changing the measured summaries would change the problem.

## 2. A fixed plant and admissible controls

Let $R,A$ be qubits with computational basis indexed by $+,-$, and let $Z_R$ have eigenvalues $+1,-1$. The desired subspace is spanned by $|++\rangle,|--\rangle$. Write
$$
 p=\rho_{+-,+-}+\rho_{-+,-+},\qquad q=\Pr(R=+).
$$
The two monitored operators are $L_\nu(t)=\sqrt{\kappa}\, b_\nu(t)Z_R$, with identity factors understood. They are equivalent to a fixed nondemolition homodyne measurement and a vacuum channel followed by a known orthogonal output mixer **before** integration. The mixer is part of the specified detector. In particular $\sum_\nu {\cal D}[L_\nu]=\kappa {\cal D}[Z_R]$.

The unmonitored actuator acts on $A$ alone by
$$
 {\cal L}_{u,w}(\rho)=u\big(\operatorname{Tr}_A\rho\otimes \operatorname{diag}(w,1-w)-\rho\big),
 \qquad 0\le u\le k,\quad 0\le w\le1 .
$$
This is a Lindblad generator with jumps $\sqrt{u w_i}\,I_R\otimes |i\rangle\langle l|$ for all $i,l$, where $(w_+,w_-)=(w,1-w)$. The two command rates are $uw,u(1-w)$. There is no side observation of the reset events.

The full filter is
$$
 d\rho=(\kappa{\cal D}[Z_R]+{\cal L}_{u,w})\rho\,dt+
 \sqrt{\kappa}\sum_\nu b_\nu(t)
 (Z_R\rho+\rho Z_R-2(2q-1)\rho)\,dW_\nu,\qquad
 dY_\nu=2\sqrt{\kappa}\,b_\nu(t)(2q-1)\,dt+dW_\nu .
$$
The innovations are independent standard Wiener processes and $\mathcal D[Z]\rho=Z\rho Z-\rho$. The diagonal dynamics admit a hidden-bit realization. The reference sign $S$ is constant, with prior $q_0$, and given $S$ the record has independent white noise with drift $2\sqrt{\kappa}\,S b(t)$. The actuator can only reset the other bit. This follows by restriction to the diagonal, or from the likelihood calculation below. It holds for all initial coherences because no off-diagonal entry feeds the diagonal. A private random seed is independent of the reference and noise.

## 3. Exact finite-bin instrument

For fixed command functions during bin $j$, propagate the actuator alone by the resulting trace-preserving channel $\Phi_j$. It commutes with operations on $R$. For an observed increment $y\in\mathbb R^2$ let $f_\pm(y)$ be the densities of $N(\pm 2\sqrt{\kappa}\,h b_j,h I_2)$ and $f_0$ that of $N(0,h I_2)$. In $R$ blocks multiply the two diagonal blocks by $f_+, f_-$ respectively and both off-diagonal blocks by $f_0(y)e^{-2\kappa h}$. Apply $\Phi_j$ to each block and divide by the trace for the posterior. Indeed, under reference Wiener measure the linear unnormalized filter multiplies the diagonal blocks by
$\exp(\pm 2\sqrt{\kappa}\int b\cdot dY-2\kappa h)$ and the off-diagonal blocks by $e^{-2\kappa h}$. Normalization by the trace and the likelihood change give the displayed full filter by Itô's rule. The stochastic integral given the increment has conditional mean $b_j\cdot y$ and variance $h(1-|b_j|^2)$ under reference measure. Integrating the unnormalized blocks gives exactly the stated factors.

The Schur multiplier is completely positive since
$$
 \sqrt{f_+ f_-}=f_0 e^{-2\kappa h|b_j|^2}\ge f_0 e^{-2\kappa h}.
$$
The integrated instrument is trace preserving. With $\ell(q)=\sqrt{q(1-q)}$, Bayes' rule gives
$$
 \mathbb E[\ell(q_{j+1})\mid\mathcal F_j]=\ell(q_j)\int\sqrt{f_+ f_-}
 =\ell(q_j)e^{-2\kappa h |b_j|^2}. \tag{2}
$$
For the full record on an interval of length $s$ the same identity has factor $e^{-2\kappa s}$, by the path likelihoods above. These statements hold for every choice of the actuator. A blind increment can leave the populations untouched by conditioning even though the measurement still dephases the joint state.

## 4. Stabilizing feedback, including initially correlated states

An unconditional reset toward a guess of $S$ could damage a perfectly matched state with unknown $S$. Instead define $d=2q(1-q)$, and set
$$
 w=q,\qquad u=k\left[\frac{p-d}{d}\right]_0^1 \quad(d>0),\qquad u=k\quad(d=0), \tag{3}
$$
where brackets clip to $[0,1]$. Use the instantaneous posterior for continuous control and the binned posterior at the left endpoint for a hold. For an interior prior the likelihood formula keeps $q$ strictly between 0 and 1 on each compact time interval almost surely. There the coefficients are locally Lipschitz. Given the observation path one can evolve the actuator blocks by the ordinary reset equation with these rates and the reference likelihoods. The actuator evolution is a convex mixture of the identity and replacements acting on $A$, preserving positivity and total probability. Boundedness and localization thus give global well-posedness. At a deterministic prior the known sign stays fixed and the reset is deterministic. The commanded gain is bounded. We do not assume (3) globally Lipschitz at a deterministic matched state. Section 6 also treats globally Lipschitz commands for practical stabilization.

For a held command the conditional mean after time $s\le h$ is
$$
 f_s=e^{-us}p+(1-e^{-us})d.
$$
In particular $f_s\le p$. For $p\ge 2d$ we have $f_s\le p[1-(1-e^{-ks})/2]$. For the continuous law the drift of $p$ is $-u(p-d)\le0$ and is at most $-kp/2$ on $p\ge 2d$.

Take $G=\sqrt{p\,\ell(q)}$, $V=p+G$. This continuous nonnegative function vanishes exactly on the target. At a bin step Cauchy–Schwarz and (2) imply
$$
 \mathbb E[G_{j+1}\mid\mathcal F_j]\le G_j e^{-\kappa h|b_j|^2}.
$$
For $p<2d$, $p<4\ell(q)^2$, so $p\le\sqrt{2}G$ since $p\le1$. For $p\ge 2d$ use the stronger contraction of $p$. In both cases
$$
 \mathbb E[V_{j+1}\mid\mathcal F_j]\le (1-c_j)V_j,\quad
 c_j=\min\left\{\frac{1-e^{-kh}}2,\frac{1-e^{-\kappa h |b_j|^2}}{1+\sqrt{2}}\right\}. \tag{4}
$$
For the continuous law $e^{\kappa t}G_t$ is a supermartingale by the same conditional Cauchy–Schwarz inequality on every interval, since $p$ is a bounded supermartingale. Consequently $G_t+\kappa\int_0^t G_s ds$ is a supermartingale by integration by parts. Combining with the drift of $p$ in the two regions gives
$$
 \mathbb E[V_t\mid \mathcal F_s]\le e^{-\lambda_0(t-s)}V_s,
 \qquad \lambda_0=\min\{k/2,\kappa/(1+\sqrt{2})\}.
$$
This avoids differentiating at a zero of $G$. In (4), $c_j$ is bounded below by a fixed positive multiple of $|b_j|^2$ for fixed $h$, by concavity. If $A_m\to\infty$, iteration gives vanishing mean, and the nonnegative supermartingale $V_m$ converges almost surely to zero. The same argument applies in continuous time for the full record. Expected leakage between bin boundaries never exceeds the previous endpoint mean. No assumption of an initially independent copy is needed for any upper bound.

## 5. Optimality against all interpolations

Let $F_j=\mathbb E p_j$ and $a=e^{-kh}$. In the fully active region use the exact $f_h$ above. In the remaining region $p<2d$ use $f_h\le p\le ap+(1-a)2d$. Since $d\le\ell(q)$, (2) yields
$$
 F_m\le a^m p_0+2(1-a)\ell(q_0)\sum_{j=0}^{m-1}a^{m-1-j}e^{-A_j}. \tag{5}
$$
In continuous time the same split gives $F'(t)\le-kF(t)+2k\ell(q_0)e^{-2\kappa t}$ almost everywhere. The integrated inequality is the analogous exponential convolution. For every positive $r<\min(k,\liminf A_m/(mh))$ eventually $A_j\ge rjh$. The geometric convolution then gives $F_m=O(e^{-rmh})$ uniformly in the initial state. This proves attainability in (1), including the coincident-rate case by taking the supremum of such $r$. A zero exponent needs no upper error estimate.

For the converse there are two distinct tests.

* Begin with a known sign and the wrong copy. With probability at least $e^{-kt}$ there has been no reset, or directly the wrong population has derivative at least $-k$ times itself, conditional on commands with the reference fixed. This gives the actuator limit.
* Begin with $I_4/4$. Given the record used for control and the independent random seed, the copy distribution is independent of $S$. Indeed it starts independent and its local channel is completely specified by these data. In particular, no drive can imprint a probing signal on the reference. The probability of disagreement is therefore at least the optimal equal-prior testing error from the record alone. Whiten the increments by $1/\sqrt h$ and stack them. The distributions are unit-covariance Gaussians of means $\pm v$ with $\|v\|^2=2A_m$. Taking the sign of their projection onto $v$ is optimal, giving
$$
 F_m\ge \Phi(-\sqrt{2A_m}), \tag{6}
$$
where $\Phi$ is the standard normal cdf. The same test in continuous time projects onto $b$ and uses $2\kappa t$ in place of $A_m$.

The negative logarithm in (6) is $A_m+O(\log(2+A_m))$, by integrating the normal density on $[x,x+1/(1+x)]$ for a lower bound and using the exponential Gaussian tail bound for the other direction. Since $A_m\le2\kappa mh$, this proves the reverse inequality in (1). If $A_m$ stays bounded, (6) gives a positive permanent floor. With all $b_j=0$ the error from $I_4/4$ is identically $1/2$ for every law. In particular no prescribed practical tolerance smaller than $1/2$ can be guaranteed across this class.

## 6. Sampling periods, practical guarantees and bandwidth

For the rotating mixer direct integration gives $|b_j|=|\mathrm{sinc}(\Omega h/2)|$. For known nonzero $\Omega$, the largest interval of safe periods starting at zero is $0<h<2\pi/|\Omega|$. The endpoint is blind. Beyond it stabilization is possible too except at the higher integer resonances. The best mean exponent is exactly
$$
 \min\{k,2\kappa\,\mathrm{sinc}^2(\Omega h/2)\}.
$$
Thus for $k\ge2\kappa$ its fractional loss is $(\Omega h)^2/12+O((\Omega h)^4)$ near zero. For any proposed positive period depending only on $\kappa,k,\lambda_0$, take a strictly smaller $h$ and $\Omega=2\pi/h$. All nominal parameters, including the full-record optimal exponent and dimensions, stay fixed. The feedback function is identical across this family. Even the full-record posterior dynamics in law are unchanged, by rotating the innovations.

This obstruction also applies to a fixed globally Lipschitz nominal feedback for **practical** stabilization. Fix $0<\eta<1/2$ and replace (3) by $u=k[(p-d)/\eta]_0^1$, $w=q$. The two command rates are globally Lipschitz in the state with constants independent of $b$. The target stays invariant. With full data, $-u(p-d)\le -kp+k(d+\eta)$ gives
$$
 \mathbb E p_t\le e^{-kt}p_0+\eta(1-e^{-kt})
 +k\ell(q_0)\int_0^t e^{-k(t-s)-2\kappa s}ds .
$$
The last term decays at any fixed rate below $\min(k,2\kappa)$ and the mean leakage never increases. The binned analogue has $a=e^{-kh}$ and
$F_{j+1}\le aF_j+(1-a)(\ell(q_0)e^{-A_j}+\eta)$, by splitting at $p=d+\eta$. There is still the same impossibility (6) at a blind period, including for any redesign of these rates.

For arbitrary $b$ with Lipschitz bound $B>0$,
$$
 1-|b_j|^2=\frac{1}{2h^2}\int_{jh}^{(j+1)h}\int_{jh}^{(j+1)h}
 |b(s)-b(t)|^2 ds\,dt\le B^2h^2/12 .
$$
Thus $h<\sqrt{12}/B$ suffices and the optimal mean exponent is at least $\min(k,2\kappa(1-B^2h^2/12))$. Equations (4) and (5) also give finite-time bounds. A constant mixer has no loss in the optimal exponent.

Finally take $b(t)=(\cos t^2,\sin t^2)$. For $x>0$, integration by parts using $(e^{it^2})'=2it e^{it^2}$ gives
$\left|\int_x^{x+h} e^{it^2}dt\right|\le 1/x$. Hence $|b_j|\le 1/(jh^2)$ for $j\ge1$. For each fixed $h$ the entire budget is finite, and (6) rules out asymptotic stabilization. This last floor may be very small when $h$ is small. The periodic family already suffices for the uniform practical impossibility.

The answer concerns raw increments of the specified outputs. For instance hardware that instead integrates $b(t)\cdot dY(t)$ retains the full reference information and restores the optimal exponent with bin updates. This follows from the same likelihood calculation. No assertion about the impossibility of such a redesign, or about all individual autonomous output models, is required for the negative answer.

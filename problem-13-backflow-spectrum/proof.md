# Attainment and the positive spectrum of the single-interval quantum backflow operator

Let $P_+$ project onto positive momentum in $L^2(\mathbb R)$, $Q_-$ onto positions $x<0$, $Q_+=1-Q_-$, and $U_T=\exp[-iTP^2/(2m\hbar)]$. Fix $T>0$. On $\mathcal H_+=P_+L^2(\mathbb R)$ the bounded self-adjoint operator

$$
D_T=P_+\big(U_T^*Q_-U_T-Q_-\big)P_+
$$

has expectation equal to the increase of the probability of finding the particle on the left over $[0,T]$. This sign counts backwards transfer positively. Translating the time window unitarily conjugates the operator on $\mathcal H_+$. Dilating momentum unitarily changes the duration, so $\sup\sigma(D_T)=c_{\rm BM}$ is independent of $T>0$.

**Theorem.** The essential spectrum of $D_T$ is exactly $[-1,0]$. Above zero it has infinitely many eigenvalues of finite multiplicity, with zero as their only accumulation point. In particular some normalized $L^2$ state of positive momentum attains $c_{\rm BM}$ on any prescribed single interval of positive finite length. Even the compression to *any bounded open interval* of positive momentum has infinitely many strictly positive and infinitely many strictly negative eigenvalues tending to zero.

Penz, Grübl, Kreidl and Wagner established boundedness, self-adjointness and noncompactness and explicitly asked whether the supremum is an eigenvalue. Kirk-Karakaya's thesis, Chapter 6, describes the suggested positive sequence and the numerical evidence. Bracken and McGuire examined a positive lower momentum cutoff numerically. Our argument addresses the spectral assertions for one interval and gives a quantitative upper bound on its high-momentum tail. An estimate of the *value* of $c_{\rm BM}$ and the spacing of its positive eigenvalues are separate problems. [Penz et al.](https://arxiv.org/abs/quant-ph/0511109) · [Kirk-Karakaya](https://etheses.whiterose.ac.uk/id/eprint/38105/) · [Bracken and McGuire](https://arxiv.org/abs/1608.07644) · [Fewster and Kirk-Karakaya](https://arxiv.org/abs/2505.13184)

## 1. A high-momentum tail estimate

Let $P_0>0$ be a lower momentum cutoff and put $\lambda=TP_0^2/(m\hbar)$. For normalized $\psi$ supported on $p\ge P_0$, we will show

$$
\langle D_T\rangle_\psi \ \le\ \frac{\epsilon}{2}\big(\sqrt{4+\epsilon^2}+\epsilon\big),
\qquad
\epsilon=\frac{\sqrt{344/5}}{2\pi\lambda}.
\tag{1}
$$

The right hand side may also be capped at 1. To prove (1), choose $0\le f\le1$ on the line. Let $f(k)=0$ for $k\le1/2$, $f(k)=1$ for $k\ge1$, and $f(k)=3t^2-2t^3,\ t=2k-1$, between those endpoints. The contraction $W=U_T f(P/P_0)$ agrees with $U_T$ on the specified input space. Its propagation from initial $y>0$ to final $x<0$ has distribution kernel $H(y-x)$, with

$$
H(s)=\frac{P_0}{2\pi\hbar}\int_{1/2}^{\infty}
 e^{-i\lambda(k^2/2+vk)}f(k)\,dk,\qquad v=\frac{ms}{TP_0},\ s>0 .
$$

On this region the Fourier kernel is the displayed oscillatory integral. Indeed finite upper momentum cutoffs converge to the multiplier strongly, and integration by parts on bounded $s$-intervals gives convergence to this kernel when tested away from $s=0$. The bound below supplies a Hilbert–Schmidt kernel on the full open quadrant by density of compactly supported tests there.

The derivative of the phase is $k+v>0$. After two integrations by parts the absolute value of the dimensionless integral is bounded by

$$
\lambda^{-2}\int_{1/2}^\infty
\left(\frac{|f''|}{(k+v)^2}+\frac{3|f'|}{(k+v)^3}+\frac{3f}{(k+v)^4}\right)dk
\ \le\ \lambda^{-2}\left(\frac{6}{(v+1/2)^2}+\frac{4}{(v+1/2)^3}\right).
$$

There are no interface terms since $f,f'$ are continuous. Both terms at the infinite endpoint vanish. The first is bounded by $1/(k+v)$. We used $\int|f'|=1$ and $\int|f''|=6$. The squared Hilbert–Schmidt norm of $Q_-WQ_+$ is $\int_0^\infty s|H(s)|^2ds$. Substituting $v$ bounds it by $(344/5)/(4\pi^2\lambda^2)$, using $\int_0^\infty v(v+a)^{-j}dv=a^{2-j}/[(j-1)(j-2)]$, $j>2$.

Set $a=\|Q_-\psi\|$, $b=\|Q_+\psi\|$, $a^2+b^2=1$. The two parts of the input give $\|Q_-U_T\psi\|\le a+\epsilon b$, since $W$ is contractive and its off-diagonal block has norm at most $\epsilon$. Hence backwards transfer is at most $2\epsilon ab+\epsilon^2 b^2$. Maximization of this two-variable quadratic form gives (1). For example, $\lambda=100$ bounds the backwards transfer by $0.013289$.

In fact the tail supremum decays faster than any inverse power of $\lambda$ at fixed $T$. For this statement take a smooth transition, flat at the endpoints. After $N\ge2$ integrations by parts the integrand is a linear combination of $f^{(j)}(k)(k+v)^{-(2N-j)}$, $0\le j\le N$, times $\lambda^{-N}$. The positive-order derivatives have fixed compact support and the $j=0$ term has integrable tail. The integral is bounded by $C_N\lambda^{-N}(1+v)^{-N}$. The change of variables in the Hilbert–Schmidt norm costs one factor of $\lambda$, giving $O_N(\lambda^{1-N})$. The constants depend on $N$. Only (1) is needed below.

## 2. No positive essential spectrum

Let $R$ project onto $p\ge P_0$ inside $\mathcal H_+$. The difference $D_T-RD_TR$ is compact. In momentum variables the kernel of $D_T$ is the negative of

$$
\frac{p+q}{4\pi m\hbar}\int_0^T e^{i(p^2-q^2)t/(2m\hbar)}\,dt .
\tag{2}
$$

This follows from the current formula on smooth compact inputs, or directly from the difference of half-line projections. The kernel is continuous on bounded rectangles. For $0<p<P_0$ and $q>2P_0+1$ its absolute value is bounded by $1/(\pi |q-p|)$, by performing the time integration. These facts put $(1-R)D_T$ and its adjoint in the Hilbert–Schmidt class. Their combinations give the compact difference.

The essential spectrum is invariant under a compact self-adjoint perturbation. Formula (1) bounds the spectral supremum of $RD_TR$, extended by zero on the low-momentum subspace, by a quantity tending to zero as $P_0\to\infty$. Also $D_T\ge-1$ because it is a compressed difference of orthogonal projections. Thus $\sigma_{\rm ess}(D_T)\subset[-1,0]$.

## 3. Every point of the negative interval is essential

Write $A=P_+Q_-P_+$ on $\mathcal H_+$, and $V_c h(p)=c^{-1/2}h(p/c)$ for a momentum dilation. For every fixed $h\in\mathcal H_+$,

$$
V_c^*D_T V_c h=D_{Tc^2} h\longrightarrow -Ah\qquad(c\to\infty).
\tag{3}
$$

Indeed $\|Q_-U_t h\|\to0$ for positive-momentum states. For $h\in C_c^\infty(0,\infty)$, the Fourier integral at $x<0$ has no stationary point. One integration by parts in $p$ bounds its magnitude by $C_h/(t+|x|)$ for $t\ge1$, whose square integrates to $O_h(1/t)$ on $x<0$. The extension follows from unitarity and density. The half-position and half-momentum projections are dilation invariant.

For completeness, $\sigma(A)=[0,1]$. In momentum variables $A$ has distribution kernel $\delta(p-q)/2+(i/2\pi)\operatorname{pv}(1/(p-q))$ for $p,q>0$, by Fourier transforming the negative-position half-line (equivalently use $e^{\varepsilon x}1_{x<0}$ and let $\varepsilon\downarrow0$). The unitary substitution $p=e^u,\ h(p)\mapsto e^{u/2}h(e^u)$ turns the principal-value term into convolution with $\operatorname{pv}[1/(2\sinh(u/2))]$. The local change in symmetric principal-value cutoff tends to zero. Subtracting $\operatorname{pv}(e^{-|u|}/u)$ leaves a difference in $L^1(\mathbb R)$. The Fourier transform of the subtracted kernel is $-2i\arctan \xi$, by integrating the derivative of $\int_0^\infty e^{-u}\sin(\xi u)/u\,du$. The Fourier transform of the remainder is continuous and tends to zero at both ends. The multiplier for $A$ is therefore real and continuous with its two limits zero and one. Its range is contained in $[0,1]$ because $A$ is a positive contraction. The closure of its essential range contains the whole interval.

For any $\alpha\in[-1,0]$, take normalized $h_n\in C_c^\infty(0,\infty)$ with $\|(-A-\alpha)h_n\|\to0$, using the spectral theorem and density. By (3), choose $c_n$ so large that the error in (3) for this $h_n$ is below $1/n$ and the support of $V_{c_n}h_n$ lies above $p=n$. These dilated vectors converge weakly to zero and are a Weyl sequence for $D_T$ at $\alpha$. This proves $[-1,0]\subset\sigma_{\rm ess}(D_T)$.

## 4. Arbitrarily many backflow directions inside every open band

Here is a general fact about the kernel. Let $w\in L^1(\mathbb R)$ be real, $\int w>0$, with entire Fourier transform $\widehat w$. A nonzero nonnegative compactly supported time window or a Gaussian satisfies these hypotheses. Apart from a positive factor, the *forward* current integrated with this window has kernel

$$
H(p,q)=(p+q)\widehat w\big((q^2-p^2)/(2m\hbar)\big).
$$

It extends to an entire function of two complex variables and is Hermitian for real $p,q$. Fix any $n$. At $p_j=-S-j$, $1\le j\le n$, its matrix divided by $2S$ tends to $-\widehat w(0) I_n$ as $S\to\infty$. For $j\ne k$ the frequency differences diverge and the Riemann–Lebesgue lemma applies. The diagonal entries converge to the claimed negative constant. Thus a strictly negative definite $n\times n$ matrix exists on the full momentum line. At $p_j=S+j$ the same argument gives a strictly positive matrix.

We next transfer either sign to test functions in a prescribed open positive-momentum band $J$. Pick $p_*$ interior to $J$ and fix the $n$ points whose matrix has the chosen sign. For target $p_j$ approximate its evaluation functional by

$$
L_{j,N}=\sum_{a=0}^{N}\frac{(p_j-p_*)^a}{a!}
  \partial^a\big|_{p_*}.
$$

Applying two such functionals to the two arguments of $H$ gives the rectangular partial sums of the joint Taylor series. They converge entrywise to the target finite matrix by entire analyticity. At some finite $N$ strict definiteness is preserved. Approximate each derivative functional by real forward finite differences of step $h>0$ at $p_*$. The two-variable finite differences converge to the mixed derivatives, so the signs persist at sufficiently small $h$, with all stencil points inside $J$. Finally replace each stencil point mass by a real, smooth unit-integral bump of small enough support inside $J$. Continuity of $H$ preserves all entries to arbitrary accuracy, with the finite coefficients now fixed. The resulting $n$ linear combinations of bumps have a strictly definite matrix for the integral form, and hence are linearly independent in $L^2(J)$. They may be orthonormalized within their span. This argument transfers signs, not the size of the original eigenvalues.

For the sharp window $w=1_{[0,T]}$, $D_T$ is the negative of this forward form. Its compression to any bounded band $J$ is compact by continuity of (2). The variational principle and arbitrary $n$ now give infinitely many eigenvalues of each sign for the compression. Extending positive subspaces by zero to $\mathcal H_+$ shows that the positive spectral projection of the unrestricted $D_T$ has infinite rank. By Sections 2 and 3 each positive spectral point is an isolated eigenvalue of finite multiplicity. Since $D_T$ is bounded, the only possible accumulation is at zero. Its top is positive and is attained by a normalized eigenvector. This concludes the proof. It says nothing about the multiplicity of the largest eigenvalue or about an embedded eigenvector at a point of $[-1,0]$.

There is also an explicit size bound in a finite band $J=(a,b)$. Center the time interval, which only conjugates by a phase. Truncate the even power series of the sinc in (2) after degree $2N$. The resulting polynomial kernel has range in the polynomials of degree at most $4N+1$ in $p$. Its rank is at most $4N+2$. The power-series remainder from the cosine integral for sinc therefore bounds singular value number $4N+3$, in decreasing order with multiplicity, by

$$
\frac{T\,2b(b-a)}{4\pi m\hbar}\,
\frac{\big(T(b^2-a^2)/(4m\hbar)\big)^{2N+2}}{(2N+3)!}.
$$

Here a uniform kernel bound times the band length bounds the operator norm of the error. Thus the existence of infinitely many backflow modes in a narrow band is compatible with small measurable transfers.

## 5. Finite controls and scope

For $m=\hbar=1$ and the centered window $[-2,2]$, use the three real step functions in the verification code on twelve bins of width $1/4$ in $p\in[0,3]$. Here the backward kernel is $-(p+q)\operatorname{sinc}(p^2-q^2)/\pi$, with $\operatorname{sinc}(0)=1$. Taylor expansion through $y^{56}$ of $\operatorname{sinc}(y)=\int_0^1\cos(ty)\,dt$ gives uniform remainder $9^{58}/59!$ on $|y|\le9$. Polynomial moments of the bins are integrated by the power rule. The remainder in each matrix entry is bounded by $6\,9^{58}\|u\|_1\|v\|_1/(\pi\,59!)$. Interval-positive pivots of the trial form minus a trial threshold times its exact Gram matrix certify

$$
\lambda_1(D_T)>0.0267,\qquad \lambda_2(D_T)>0.000018,\qquad
\lambda_3(D_T)>0.0000000019 .
$$

These numerical lower controls are independent of the argument for infinitely many eigenvalues. The first is weaker than familiar lower bounds on $c_{\rm BM}$. The companion paper gives the sharp threshold for Lorentzian temporal averaging with an energy floor and a momentum-concentration inequality for sharp-interval trials. [Interval check](spectral_check.py) · [Output](verification.json) · [Companion estimates](detector.md)

Problem 13 grades a *smaller numerical universal upper bound*. The reported target-wide community upper bounds are $0.038589314$ and $0.038587988$. This submission requests mathematical review of structural results without supplying a replacement number for those certificates. [Problem 13](https://openrsi.foundation/openrsi-physics/#task-quantum-backflow-bound-v2) · [Belenky, #91](https://github.com/OpenRSI-Foundation/physics-commons/issues/91) · [Irwin, #161](https://github.com/OpenRSI-Foundation/physics-commons/issues/161)

**Prior claim and cutoff disclosure.** The task card mentions a post-freeze enclosure report. After saving a dated copy of the present spectral proof and computation, we checked the bibliographic abstract for attribution. Yukie Maeda's November 25, 2026 preprint already claims containment of the essential spectrum in $[-1,0]$, attainment, and simplicity of the largest eigenvalue. Maeda therefore has an earlier public claim to attainment and to that containment. Our proof gives a propagation estimate, the reverse essential-spectrum inclusion, infinite backflow index in every open positive-momentum band and the separate Lorentzian threshold. No proof or computational input from the post-freeze report was used. We request comparison of the precise scopes and make no claim of worldwide priority. [Maeda, v1.0](https://doi.org/10.5281/zenodo.24528980)

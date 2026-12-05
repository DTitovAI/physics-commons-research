# Constructive transfer from the Gaussian experiment

This proof gives explicit finite inner and outer lengths, including an example at $q=0.13397459$. It bounds the errors in replacing the finite qubit experiment with one Gaussian mode. It also supplies a direct reverse channel for the one-parameter family used in the proof. The channel is the spin-to-oscillator construction of Guţă and Kahn in the reverse direction. The error estimates below specify all constants needed here. [Guţă and Kahn, Sections V–VI](https://arxiv.org/abs/quant-ph/0512075) · [Arithmetic verifier](constructive.py)

Use the notation $a,b,\mu,v,V_0,\kappa$ of the main proof for equal bit and phase errors. Let $m$ be an even square, fix $T>\mu$, and suppose $T/\sqrt m<1/2$. Set $p=q/(1-q)$, $L=bT/(2a)$, $A=bT/(2\sqrt a)$, $n_0=q/a$. The following positive bounds will control moments of a displaced thermal oscillator:
$$H_j=2^{2j-1}(j!n_0^j+A^{2j}),\qquad
 M_1=1+H_1,\qquad M_3=1+7H_1+6H_2+H_3.$$

## One reverse channel for all local parameters

For $|s|\le T$, the Bloch vector of the physical qubit is $(bs/\sqrt m,0,a)$. Its length differs from $a$ by at most $b^2T^2/(2am)$. Replace its spectrum by that of $\tau_0=\operatorname{diag}(1-q,q)$ at fixed axis. The trace norm of the difference of the two product states is at most
$$d_{\mathrm{sp}}=\frac{b^2T^2}{4a}\sqrt{\frac{2}{m q(1-q)}}.$$
Indeed, the single-copy eigenvalue difference is half the Bloch-length difference. Use binary relative entropy $D(q'\|q)\le(q'-q)^2/[q(1-q)]$, tensor additivity and Pinsker in natural logarithms. Replacing the rotation angle $\arctan(bs/(a\sqrt m))$ by $bs/(a\sqrt m)$ costs at most $d_{\mathrm{ang}}=b^3T^3/(3a^3\sqrt m)$ in product trace norm. This follows from $|x-\arctan x|\le |x|^3/3$, the qubit rotation generator norm $1/2$, and the tensor telescoping inequality.

Resolve $m$ qubits into two-row irreducibles, indexed by $0\le l\le m/2$, $h=m-2l$, $g_l=\binom ml-\binom m{l-1}$. In the fixed-spectrum model the sector weight
$$w_l=g_l(1-q)^{m-l}q^l\frac{1-p^{h+1}}{1-p}$$
is independent of the rotation. In each sector embed the normalized spin basis into Fock levels $0,\ldots,h$. The central spin state is the geometric thermal distribution cut at $h$ and normalized. The full thermal state is $\tau=(1-p)\sum_{k\ge0}p^k |k\rangle\langle k|$. Their embedded trace-norm distance is $2p^{h+1}$.

Define the reverse channel by drawing $l$ with weights $w_l$, compressing the Fock state onto levels through $h$ and sending the excess trace to the ground state, adjoining the maximally mixed multiplicity factor, and undoing the Schur transform. Compression includes projection on both sides, so it discards coherences between the kept and omitted subspaces and is trace preserving.

Here is a uniform rotation error. Write $u=bs/(2a)$, $N$ for oscillator number, and write the generators of the two unitary rotations in the common Fock basis. Their creation coefficients on level $k$ are
$$u\sqrt{k+1}\sqrt{(h-k)_+/m},\qquad u\sqrt{k+1}\sqrt a.$$
The lowering coefficients are the negatives of the adjacent creation coefficients. The first generator is zero beyond the finite spin subspace. For all $k$,
$$\left|\sqrt{(h-k)_+/m}-\sqrt a\right|\le \frac{|h/m-a|+k/m}{\sqrt a}.$$
By the triangle inequality for the two weighted shifts, the norm of their generator difference on a vector $\psi$ is bounded by
$$\frac{2L}{\sqrt a}\left[|h/m-a|\|(N+1)^{1/2}\psi\|+m^{-1}\|(N+1)^{3/2}\psi\|\right].$$

Apply Duhamel's formula to each initial number vector, integrating along the oscillator displacement by $r u\sqrt a$ for $0\le r\le1$. Number vectors after displacement have all needed moments, so the differentiated unitary path is in the generator domains. The trace-norm distance of two pure-state projectors is at most twice the norm of the vector difference. Average over the thermal weights, using Cauchy–Schwarz for each moment. A displaced thermal state is a mixture of coherent states of amplitude $z+ru\sqrt a$, where the circular complex Gaussian $z$ has $\mathbb E|z|^{2j}=j!n_0^j$. This representation follows by expanding coherent states in the number basis and integrating their complex Gaussian weight. Its conditional number given that amplitude is Poisson with mean $\lambda=|z+ru\sqrt a|^2$. Thus $\mathbb E\lambda^j\le H_j$, $\mathbb E(N+1)\le M_1$ and $\mathbb E(N+1)^3\le M_3$, using the Poisson cubic moment. In sector $l$ the resulting trace-norm error is at most $4L(|h/m-a|\sqrt{M_1}+\sqrt{M_3}/m)/\sqrt a$ plus the central thermal cutoff error. Trace-norm contraction under compression preserves this estimate.

Two elementary estimates finish the sector average. Since $w_l\le \Pr[\operatorname{Bin}(m,q)=l]/(1-p)$, Cauchy–Schwarz bounds $\mathbb E_w|h/m-a|\le 2\sqrt{q(1-q)/m}/(1-p)$. Multiplying the binomial term by $p^{h+1}$ exchanges $q$ and $1-q$ up to the prefactor $p$. Therefore
$$\mathbb E_w p^{h+1}\le\frac{p}{1-p}\Pr[\operatorname{Bin}(m,1-q)\le m/2]\le \frac{p}{1-p} b^m.$$
The last inequality follows by the exponential Markov bound for the fair midpoint. The program further uses $b^m\le1/[m(1-b)]$.

Together these arguments bound the trace-norm distance of the actual $m$-qubit state and the reverse-channel image of the Gaussian state of mean $(\kappa s,0)$ by
$$d_E=d_{\mathrm{sp}}+d_{\mathrm{ang}}+\frac{2p b^m}{1-p}
+\frac{4L}{\sqrt a}\left[\frac{2\sqrt{q(1-q)}}{(1-p)\sqrt m}\sqrt{M_1}+\frac{\sqrt{M_3}}m\right].$$

## Finite classical priors and Bob's channel

Let $t_0=2\exp[-(T-\mu)^2/(2v)]$. Conditioning the Gaussian prior on $[-T,T]$ costs at most $2t_0$ in $L^1$ or output trace norm. Snap $s$ to the nearest lattice point $j/m$ inside this interval, with reflected assignments for the negative class. This changes the two product experiments by at most $1/\sqrt m$ in their respective norms: one qubit has trace-norm change $b|s-s'|/\sqrt m$, one classical sign has $L^1$ change $a|s-s'|/\sqrt m$, and product differences telescope.

For an entirely dyadic prior there are $D=2Tm+1$ sites when $T$ is integral. Round all forward masses downward to multiples of $2^{-K}$, then add the missing mass to the zero site and reflect the result for the negative class. The $L^1$ change is at most $2D2^{-K}$. Choose $K$ with $2^K\ge 2D\sqrt m$. Because $m$ is a square power of two, the conditional binary encoder probabilities $(1+j/(m\sqrt m))/2$ are dyadic as well. Petz affinity monotonicity and its square-root trace-norm continuity now give the finite estimate
$$C_E^{(m)}\ge C_E^{\mathrm G}-2\sqrt{d_E+2t_0+2/\sqrt m}.$$

For Bob, given $s$ write $z=as/\sqrt m$. His standardized sum of signs has matched Gaussian law $N(as,1-z^2)$. The classical Berry–Esseen inequality with constant one compares their distribution functions to within $2/\sqrt m$, since a sign has standardized third absolute moment $(1+z^2)/\sqrt{1-z^2}<2$ for $|z|<1/2$. The distance from the matched Gaussian to $N(as,1)$ in total variation is at most $z^2$, by the normal relative entropy and Pinsker. Thus the uniform Kolmogorov discrepancy is at most $d_B=2/\sqrt m+a^2T^2/m$. [Shevtsova on the Berry–Esseen constant](https://arxiv.org/abs/1111.6554)

Partition $[-R,R]$ into $J$ intervals of width $h_0=2R/J$ plus two tails. The $L^1$ distance of the binned finite distribution to the binned unconditioned $N(\pm a\mu,\sigma_B^2)$, $\sigma_B^2=1+a^2v$, is at most
$$D_B=2(J+2)d_B+2t_0+2/\sqrt m.$$
Each bin costs at most twice the CDF error. The conditioning, grid and probability rounding are global distribution errors, so their costs enter only once. The probability affinity increases under binning. On an interior bin the likelihood ratio of the two Gaussians changes by a factor at most $\exp(2a\mu h_0/\sigma_B^2)$. Expressing each density as their geometric mean times a square root of the likelihood ratio or its reciprocal bounds the binned affinity by at most $\exp(a\mu h_0/\sigma_B^2)$ times the integral affinity there. The total contribution of both tail bins is at most $2\exp[-(R-a\mu)^2/(2\sigma_B^2)]$ for $R>a\mu$, by Cauchy–Schwarz and a normal tail bound. Therefore
$$C_B^{(m)}\le e^{a\mu h_0/\sigma_B^2} C_B^{\mathrm G}
+2e^{-(R-a\mu)^2/(2\sigma_B^2)}+2\sqrt{D_B}.$$

The program first takes $T,R,J$ large enough for the three errors independent of $m$, then increases the square power of two $m$ until the two finite bounds are strictly ordered. With a strict Gaussian margin this procedure always terminates at finite input sizes (with adequate arithmetic precision). The outer even length uses the finite testing inequality of the main proof. At $q=0.13397459$, one illustrative choice has $m=2^{320}$ and $n=2^{53}$. The $2^{373}$ raw bits per logical trial make the distinction between mathematical achievability and practical throughput particularly important. [Outer-block proof](proof.md#an-affinity-test-with-a-finite-outer-block)

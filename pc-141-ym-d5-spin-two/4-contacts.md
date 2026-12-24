# 4. Centered contacts and a local tensor probe

## A conserved extension

Assume the hypotheses of part 1. Set $q=p^2$ for Euclidean Fourier momentum and define
$$
D_{ij}=q\delta_{ij}-p_ip_j,\qquad
I_s(D)_{ij,kl}=(D_{ik}D_{jl}+D_{il}D_{jk})/2,\qquad
L(D)=I_s(D)-D\otimes D/2.
$$
For $q>0$ let $P=D/q$ and $P_2=L(P)$. This is the orthogonal projection onto transverse traceless symmetric tensors. We use the Fourier convention in which $(q+m^2)^{-1}$ has kernel $e^{-mR}/(4\pi R)$.

In the timelike rest plane the trace and the real two-dimensional traceless space are inequivalent under $O(2)$. Reflections make the two helicity weights equal. The shell covariance is $P_2/2$ times $d\rho_2$ plus $P\otimes P/4$ times $d\rho_0$, using the appropriate transverse metric on that plane. The normalization follows by taking the trace over either the traceless space or both index pairs. In Minkowski space the corresponding positive transverse matrix is $U_{\mu\nu}=p_\mu p_\nu/m^2-\eta_{\mu\nu}$, substituted for $P$ in both formulas.

There is a useful infrared constraint independent of any gap assumption. In an annulus $1\le |k|\le2$, $0<m\le1$, the 00,00 entry equals
$$
\frac{|k|^4}{4m^4}(d\rho_2+d\rho_0)
$$
relative to $d\lambda_m$. Positivity and local finiteness on the resulting compact set therefore imply $\int_{(0,1]}m^{-4}(d\rho_2+d\rho_0)<\infty$. A null term has the form $a\,p^{\otimes4}d\lambda_0$ with $0\le a<\infty$ by the same annulus and the null argument. It is invisible to both contractions of part 2.

Define the following representative of the centered pair, with zero one-point contact convention,
$$
\widehat C(p)=\tfrac12 L(D) I_2(q)+\tfrac14 D\otimes D\,I_0(q)+a\,D\otimes D/q,
\qquad
I_j(q)=\int_{(0,\infty)}\frac{d\rho_j(m)}{m^4(q+m^2)}.
$$
Here the final $/q$ divides the entire tensor product. At $p=0$ take the continuous value zero. For $q\le1$ the infrared estimate and the ultraviolet tail give $I_j(q)=O(1/q)$. For $r=|p|\ge1$, part 3 gives $\int_{(0,r]} m^{-4}d\rho_j=O(r)$ by summing dyadic shells. Also $\int_{(r,\infty)} m^{-6}d\rho_j=O(1/r)$. Thus $I_j=O(1/r)$ and $\widehat C=O(1+r^3)$.

For fixed nonzero spatial momentum, at the positive-time Euclidean pole $p_3=i\sqrt{|k|^2+m^2}$ one has $D=-m^2(\delta+pp^t/m^2)$. The parenthesis is the continued $U$ with one factor of $i$ per time index. The two factors of $-m^2$ cancel the denominator $m^4$. The massless pole gives $p^{\otimes4}$. Equivalently, apply the displayed polynomial derivatives directly to the scalar Yukawa kernel at positive time. First use bounded mass ranges away from zero. The infrared estimate and exponential decay on compact positive-time sets pass the differentiated kernels to the limit, and the Fourier bounds above give distributional convergence on all tests. The massless term is locally integrable. This verifies agreement at positive time and by rotation at all noncoincident points, without summing potentially divergent individual contact subtractions.

The divergence of either pair vanishes identically, including at coincidence. Single and double traces give representatives for $S,E$ and $E,E$ respectively, namely
$$
\tfrac12 qD I_0(q)+2aD,\qquad q^2 I_0(q)+4a q .
$$
The terms proportional to $a$ in these traces are contacts. The spin-two summand is itself conserved and traceless everywhere. For fixed separated fields this solves the homogeneous centered two-point conservation problem. It assumes the freedom to choose a contact prescription. It does not identify a regulator prescription, fix the physical translation charge, or prove contacts with additional insertions.

## Local ambiguity and leading coefficients

Among $O(3)$-covariant pair-symmetric conserved extensions obeying this Fourier growth bound, any difference is supported at the origin in position space. It is a polynomial of degree at most three in momentum. Parity removes odd degrees and conservation kills the constant. A homogeneous quadratic difference, at $p\ne0$, is $q(uP_2+v P\otimes P)$ by the transverse $O(2)$ decomposition. The coefficient of $p^{\otimes4}/q$ must vanish, requiring $v=-u/2$. Conversely
$$
u q\big(I_s(P)-P\otimes P\big)
$$
is polynomial and conserved. Its trace is $-uD$. Hence a fixed mixed trace removes the freedom. In particular the separately traceless conserved extension of the separated spin-two summand is unique within this class. The full covariance is unique if one also imposes $o(q)$ at zero for a fixed null coefficient after subtracting the null term. Indeed $q I_j(q)\to0$ by dominated convergence.

Part 3 gives $r I_j(r^2)\to5\kappa_j\pi/2$. To see it, scale $m=rx$ and integrate $1/[x^4(1+x^2)]$ against $r^{-5}d\rho_j(rx)$. On compact positive intervals the limit measure is $5\kappa_j x^4 dx$. The large tail beyond $A>1$ costs $O(1/A)$ and the small tail below $\delta$ costs $O(\delta+1/r)$ by the two bounds above. Thus in the stated normalization
$$
\widehat C(p)=\frac{3r^3}{256b^2}\,(P_2+P\otimes P)+o(r^3).
$$
This is also a check against the known one-loop normalization discussed in part 5.

## A local descendant at cutoff and in the limit

For a smooth compactly supported symmetric test $H$, define
$$
X_K(H)=\sum_{ij} S_{K,ij}\big((L(D)H)_{ij}\big),\qquad
S_{K,ij}(f)=\mathcal T_K(f\mathsf m_{ij}).
$$
Here $p$ denotes $-i\partial$ acting on the continuum tests before the sampling prescribed by the tensor label. The resulting linear combination is gauge invariant and supported on the original test sampling sites with the original local plaquette and bond stencils. The identity $D^2=qD$ and $\operatorname{tr}D=2q$ show that $X_K$ kills trace tests, symmetric gradient tests and scalar improvements of the form $D\Phi$ algebraically, already at cutoff in this test convention. This is no assertion of an exact lattice Noether identity.

Suppose in addition that the separated mixed tensor cumulants at cutoff obey the [YM3 II (E5)(i) hypothesis](https://github.com/ethanwsussman/Yang--Mills-LLM-experiment/blob/3932084a9b82fc79466b4a2faad9ec032b637445/YM3/YM3_II.tex#L481-L482) with factor $60^n C_n(d;R)b_K^{-n}$ for tests in balls of radius $R$ with the required distance $d$, and converge on the same centered component for the limit assertion. Here $b_K$ is the scale label in the bound, bounded below. Define $M_4(H)$ as the largest sup norm of any fourth derivative of any entry. Each entry of $D$ has differential coefficient norm at most two after cancellation, so each component of $L(D)H$ costs at most $9\cdot6 M_4(H)$. The combined label $\sum_{ij}\mathsf m_{ij}(L(D)H)_{ij}$ costs at most $486 M_4(H)$ in max-entry norm since $|\mathsf m_{ij}|_\infty\le1$. No support enlargement of the tests occurs. Therefore for a word of $n$ insertions of $X_K,S_{K,ij},E_K$ the bound is
$$
60^n C_n(d;R)b_K^{-n}
\prod_{X}486 M_4(H)\prod_{S,E}\|f\|_\infty .
$$
Centered moments have the sum of products of these bounds over partitions without singletons, taking the factors at their own orders. Limits follow by linear substitution on each test. This transfers the assumed estimates, without deriving them from gauge integration.

On a timelike shell $L(D)$ multiplies the spin-two amplitude by $m^4$ and kills the scalar. It annihilates the null $p\otimes p$ as well. Hence $d\rho_{X,2}=m^8 d\rho_2$ and integration by parts in part 3 yields $\rho_{X,2}((0,M])\sim(5/13)\kappa_2 M^{13}$. This gives a nonzero local fourth-derivative probe in the assumed limit. It has higher dimension than the stress. Adding a scalar improvement to $S$ leaves its timelike spin-two projection unchanged, and rescaling $S$ by $Z$ multiplies that weight by $Z^2$. Arbitrary additional tensor mixing requires separate control.

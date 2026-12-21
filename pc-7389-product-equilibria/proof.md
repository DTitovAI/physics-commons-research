# Gibbs correspondence for a finite product of spins and selection after a quench

## 1. A quenched correspondence

On $\mathbb Z^d$ write $\sigma_X=\prod_{x\in X}\sigma_x$ for Ising spins. At inverse temperature $0<\beta<\infty$ use log weight terms $+\beta J_X\sigma_X$. Let $F$ be **any** finite nonempty set and put
$$
  (A\sigma)_x=\tau_x=\sigma_{x+F},\qquad
  P(Y)=\mathop{\triangle}_{y\in Y}(y+F).
$$
Let $K_Y$ be a stationary collection of real coefficients on nonempty finite sets with $\mathbb E S_0<\infty$, where $S_i=\sum_{Y\ni i}|K_Y|$. Define $J_{P(Y)}=K_Y$ and put all other interactions equal to zero. For the quench problem take independent coefficients as in its statement. Deterministic coefficients are allowed as degenerate laws.

**Theorem.** For almost every realization and fixed $\beta$, pushing forward by $A$ gives an affine bijection of the entire set of Gibbs measures for $J$ onto that for $K$. The inverse uses uniform Haar probability on each fiber. No spatial invariance of an individual equilibrium is required. In particular, uniqueness for $K$ implies convergence of the quench in [PC-7389](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7389) whenever its dynamics are well defined. Section 5 also treats a class with phase coexistence.

Represent $E$ by $p_E=\sum_{x\in E} X^x$ in the Laurent polynomial ring over $\mathbb F_2$, and put $p=p_F$, $\bar p=p(X^{-1})$. The equality $p_{P(Y)}=p\,p_Y$ shows injectivity of $P$, since this ring is a domain. Thus $\sigma_{P(Y)}=\tau_Y$, and stationarity and independence pass to $J$. The expected absolute interaction sum at a site is at most $|F|\mathbb E S_0$. Each finite list of output coordinates is a linearly independent list of binary forms by the same injectivity, so every assignment occurs. Compactness gives surjectivity on the infinite product.

## 2. Flips and tail decorrelation

Write $T_Q$ for changing the sign on a finite set $Q$. Such a microscopic change flips exactly the effective set $D$ with $p_D=\bar p\,p_Q$. If $\Gamma$ is Gibbs for $J$, finite-volume conditional change of variables gives
$$
 \Gamma(g\circ T_Q)=\Gamma(g\,W_D\circ A),\qquad
 W_D(\tau)=\exp\left(-2\beta\sum_{Y:\ |D\cap Y|\ {\rm odd}} K_Y\tau_Y\right).
 \tag{1}
$$
The right side means the expectation of $g(\sigma)W_D(A\sigma)$. All incident sums are absolutely convergent almost surely. For realizable $D$ we have $\Gamma(W_D\circ A)=1$.

Take deterministic sets $L_n$ of bounded cardinality escaping every fixed box. By Fatou,
$$
 \mathbb E\liminf_n\sum_{j\in L_n}S_j\le\sup_n|L_n|\mathbb E S_0<\infty .
$$
Select a subsequence at the fixed realization with this sum bounded. Only countably many deterministic sequences are used below. Thus these selections can be made on a common event of probability one. The functions $W_{L_n}$ are bounded above and bounded away from zero along the subsequence.

For an extreme Gibbs state $\Gamma$ and every fixed bounded measurable $g$,
$$
 \Gamma(g\,W_{L_n}\circ A)-\Gamma(g)\Gamma(W_{L_n}\circ A)\longrightarrow0. \tag{2}
$$
Indeed, at a fixed box $\Lambda$, delete all terms in the exponent that might depend on $\sigma_\Lambda$. Their absolute sum is bounded by
$$
 2\beta\sum_{j\in\Lambda-F}\sum_{Y\ni j,\,Y\cap L_n\ne\varnothing}|K_Y|=o(1).
$$
Here $\Lambda-F=\{x-f:x\in\Lambda,f\in F\}$. Each finite $Y$ eventually misses $L_n$, so summability applies. The remaining exponential is uniformly bounded and measurable outside $\Lambda$. Its covariance with $g$ is controlled by a constant times $\|\Gamma(g\mid\sigma_{\Lambda^c})-\Gamma(g)\|_1$. Take a limsup first in $n$ and then grow $\Lambda$. The reverse martingale theorem gives zero, because a tail event of probability strictly between zero and one would split the extreme state into two different Gibbs measures.

## 3. The image satisfies the effective specification

A single effective flip need not have a finite preimage. Fix $i$ and $f_0\in F$. For $m=2^n$ use
$$
 p_{Q_n}=X^{i+mf_0}\bar p^{m-1}.
$$
In characteristic two, $\bar p^m=\sum_{f\in F}X^{-mf}$. Thus $D_n=\{i\}\cup L_n$, where $L_n=\{i+m(f_0-f):f\in F,\ f\ne f_0\}$ escapes. For a singleton stencil no remote part is needed. Along the bounded subsequence of Section 2, interactions meeting both $i$ and $L_n$ have vanishing absolute sum, so $W_{D_n}=W_{\{i\}}W_{L_n}(1+o(1))$ uniformly. Pass to a further subsequence with $\Gamma(W_{L_n}\circ A)\to c>0$.

For $\nu=A_*\Gamma$, use (1) on $g=f\circ A$ for an effective cylinder function $f$, and (2) on $(fW_{\{i\}})\circ A$. Then
$$
 \nu(f\circ T_{\{i\}})=c\,\nu(f W_{\{i\}}).
$$
The cylinder identities give equality of measures, hence the formula holds for every bounded measurable test. Applying the flip twice and using $W_{\{i\}}(\tau)W_{\{i\}}(T_{\{i\}}\tau)=1$ gives $c^2=1$. Thus $c=1$. These are the one-site odds for the $K$ specification. In any finite volume, conditional on the exterior, use successive flips to recover all ratios. The weights are positive, so this determines the full conditional law.

## 4. Uniqueness of the lift

Suppose $p$ does not divide $p_E$. There exist exponents $t_n$ in the support of $p_E p^{m-1}$ whose distance to $mF$ tends to infinity. Otherwise, along an infinite subsequence the entire support lies within fixed-radius boxes about $mf$. Write the product as $\sum_{f\in F}X^{mf}R_{f,n}$ with uniformly bounded supports for the $R_{f,n}$. Multiply by $p$. The right side of the resulting identity is $p_E p^m=\sum_{f\in F}X^{mf}p_E$. Once the clusters separate, comparison gives $pR_{f,n}=p_E$, a contradiction.

Set $p_{Q_n}=X^{t_n}\bar p^{m-1}$. The parity of $|Q_n\cap E|$ is the selected coefficient and is one. The effective flip $D_n=t_n-mF$ escapes. Its weight has expectation exactly one by (1). Along the subsequence from Section 2 we obtain
$$
 -\Gamma(\sigma_E)=\Gamma(\sigma_E W_{D_n}\circ A)\longrightarrow\Gamma(\sigma_E).
$$
All such moments vanish. If $p_E=p\,p_Y$, the moment is already $\nu(\tau_Y)$. The two assertions determine every finite marginal. They hold for all Gibbs states since the specification is continuous for fixed summable disorder and the Gibbs set is compact convex. The identities with $c=1$ and the moment identities are closed and affine on continuous tests, so pass from extreme states by the closed convex hull theorem.

The same moments hold for the Haar lift. A continuous sign character trivial on $\ker A$ descends to a continuous sign character on the compact quotient, which is the full effective product. Such a character depends on finitely many coordinates and is $\tau_Y$ for some $Y$. Every other character averages to zero on a fiber. Fiber averaging of a continuous function is continuous by averaging over the compact kernel and then descending to the quotient. Finally $T_Q$ takes uniform measure on a fiber to uniform measure on the fiber over $T_D\tau$. The effective Gibbs change of variables therefore gives (1) for the lift of every effective Gibbs state. The one-site odds imply it is Gibbs, proving both directions.

## 5. Consequences for actual heat-bath quenches

Use the rate-one microscopic heat baths and independent fair starting spins in the question. The argument does not assume the induced process on $\tau$ is an effective single-spin heat bath. We use [#3958, sections 1–4](https://github.com/DTitovAI/physics-commons-research/blob/f6ed0cb15bb579b1d977e6e052c3674676fa8e27/pc-7389-gibbs-support/proof.md) to obtain Gibbs support of every quenched accumulation point. For clarity, the input follows by differentiating finite-marginal entropy relative to free boundary at fixed disorder. Conditioning on the other spins in a cube, let $a$ be the current plus probability, $b$ the averaged heat-bath probability, and $c$ its free version. The derivative contribution is
$$
 (b-a)(\operatorname{logit}a-\operatorname{logit}c)
 \le -4(a-b)^2+2\beta\sum_{X\ni i,\ X\not\subset\Lambda}|J_X|.
$$
The last term vanishes in expected spatial average as cubes exhaust the lattice, by truncation. The initial expected entropy per site is at most twice $\beta$ times the expected incident sum. Conditional Jensen bounds the squared local discrepancy on any fixed window by the corresponding averaged square. Stationarity and growing the windows give a finite time integral of the expected squared one-site conditional discrepancy. For almost every disorder, every cylinder discrepancy is then square integrable. It is uniformly continuous in time by finite rate on local functions and uniform approximation of conditional probabilities by truncation. Therefore each discrepancy tends to zero. Compactness and positivity yield the Gibbs assertion. If only one accumulation point is possible for almost every disorder, convergence of the joint law follows by bounded convergence. We assume well-defined covariant dynamics as in the question.

**Parallel lines with disorder.** Let all effective interactions lie within lines parallel to a coordinate direction, with finite expected absolute weight crossing a fixed cut of each line. By stationarity and recurrence there are cuts arbitrarily far on both sides with uniformly bounded crossing weight for almost every realization. On intervals between those cuts all boundary laws give Gibbs probabilities with ratios uniformly bounded, by comparing energies and normalizers. Any two line Gibbs measures are thus mutually absolutely continuous with bounded density. With one extreme, the density is exterior-measurable for each interval by equality of conditionals, hence constant by tail triviality. This gives uniqueness, as detailed in #3958. Conditional on every other line, the law on a line must equal its unique Gibbs law. This gives product uniqueness and hence convergence after *any* finite nonempty product substitution above. For example a triangular stencil turns effective fields and horizontal bonds into overlapping three- and four-spin terms in two dimensions.

**Selection despite coexistence.** In $\mathbb Z^3$ use $F=\{0,e_1,e_3\}$. For $K$ take ordinary homogeneous ferromagnetic nearest-neighbor bonds of the same strength in each horizontal square-lattice plane, zero field and no vertical bonds. The resulting microscopic interactions have orders four and six and cross planes. Fix a temperature below the critical temperature of the effective planar Ising model. The [Aizenman–Higuchi classification, Coquille and Velenik, Corollary 1.1](https://arxiv.org/abs/1003.6034) gives precisely mixtures of plus and minus on each plane. Distinct product states lift to distinct microscopic equilibria.

For any choices $s_z=\pm1$ of plane signs, multiplying microscopic spins in plane $z$ by $s_{z-1}$ multiplies each effective spin in plane $z$ by $s_z$. Every microscopic term is invariant. The fair initial law and heat baths commute with these changes of signs. The finite-range dynamics are well defined. Thus each accumulation law has image invariant under individual plane flips. Conditional on all other effective planes, the state on a plane is Gibbs there by the specification, and flip invariant by disintegration. Hence it must be the symmetric half-mixture. Conditioning out one plane at a time fixes every finite family to the product of these mixtures. By Section 4 only its Haar lift can occur. This proves convergence for this model even in the coexistence regime.

These are classes within the question. There is no assertion of convergence for an arbitrary mixed spin glass without a representation or a selection argument.

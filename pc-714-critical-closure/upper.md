# Prediction from a rough start on a fixed box

Working proof for PC‑714 · 12 December 2026 · Denis Titov (DTitovAI), Independent researcher · Developed with OpenAI Codex · Local research draft

## 1. Experiment

Use the three-torus of period $2\pi$ with probability volume. Write $\langle\cdot,\cdot\rangle$ for the real spatial pairing and $\mathbb P$ for the Leray projector retaining the constant mode. Let $0<h<1/2$. Every realization of the divergence-free initial velocity $a$ obeys
$$
 \|a\|_\infty+[a]_{C^h}\le1.
$$
A different fixed positive bound changes constants. Take any probability law on unforced Leray–Hopf trajectories of viscosity $\nu>0$ with those starts, using the weakly continuous representative and the energy inequality from zero. The usual Galerkin construction gives such solutions for deterministic data. The claims about arbitrary laws only require that they are supported on these trajectories. No assumption is imposed on the spatial regularity after time zero beyond the weak-solution requirements.

Use $P$ for projection onto the six wave vectors of length one. Per path put
$$
 E(u)=\tfrac12\|Pu\|_2^2,\qquad J(u)=\langle\nabla Pu,u\otimes u\rangle,\qquad
 I(t)=\int_0^t J(u(s))\,ds.
$$
Here $J$ is instantaneous nonlinear input to the first shell and $I$ is net accumulated input. Its negative is net export. There is no viscosity subtraction hidden in $J$. The weak equation tested on six modes gives $E'=J-2\nu E$ almost everywhere. $J(u(t))$ itself is defined at every time by the pairing. The three prediction targets are the expectations of $J(u(t)),I(t),E(u(t))$. Errors are absolute, in fixed units. The same upper argument works for any fixed finite set of modes with the corresponding modewise viscous factors, and hence for low-pass spatial correlations. No uniformity as the observed cutoff increases is intended.

The data through order $m$ are the initial tensor functions $M_j(x_1,\dots,x_j)=\mathbb E[a(x_1)\otimes\cdots\otimes a(x_j)]$, $1\le j\le m$, at arbitrary positions. For homogeneous laws some arguments can be translated out. Orders refer to the number of factors, not the number of sensor positions. The minimax risk is the infimum over all rules of the supremum absolute error over laws and any allowed data errors, at given $h,t,\nu$. Conditional solutions need not be unique.

Set
$$
 K=t^{-1/(1-h)},\qquad L_h(X)=\sum_{1\le l\le X,\ l\ {\rm dyadic}}l^{1-3h}.
$$
Throughout, $0<t\le t_h$ is small and $0<\nu\le t^{(1+h)/(1-h)}$. Thus $\nu tK^2\le1$. This is a joint high-Reynolds-number, short-time range. It does not describe $t\downarrow0$ at fixed positive viscosity. All implicit constants may depend on $h$, the fixed box, test and cutoffs but are independent of the initial law, viscosity in this range and time in this range.

**Upper bounds.** For $J$ the worst-case errors achievable from exact data through orders two, three and four are respectively
$$
 O(1),\qquad O(tL_h(K)),\qquad O(K^{-2h}).
$$
For $I$ and $E$ multiply the three bounds by $t$. The order-four estimate also holds with any higher moment budget. Matching lower bounds, including the logarithm at $h=1/3$, are in [the examples](lower.md). The dependence on measurement noise is in [the stability calculation](noise.md).

## 2. A scale-dependent comparison field

Let $S_N$ be a smooth scalar Fourier cutoff, equal to one on $|k|\le N$ and zero on $|k|\ge2N$, real and even. Write $v$ for the smooth Euler evolution from $b=S_N a$. Choose $N$ dyadic in $[c_h K/2,c_h K]$ with $c_h>0$ fixed sufficiently small. We use $t\lesssim N^{h-1}$, $t\asymp N^{h-1}$ and $\nu\lesssim N^{-1-h}$. Shrink $t_h$ so that $N$ is large. The reference solution is only used to prove estimates. Evaluating the prediction rule requires no evolved velocity.

Here and below the dyadic blocks have scale $l=1,2,4,\ldots$, with the lowest block including the few low modes. On an annulus any smooth multiplier of order $d$ with uniformly bounded rescaled derivatives has a convolution kernel of $L^1$ norm $O(l^d)$. Its absolute moment of distance to power $\rho\ge0$ is $O(l^{d-\rho})$. Indeed periodize the rescaled inverse Euclidean Fourier transform and integrate the rapidly decaying majorant, using the shortest torus distance. The fixed finite low block can be treated separately. Products paired at zero frequency must have at least two comparable largest frequencies unless all are bounded. These facts will also be used for tensor contractions.

For $0\le s\le t$ we claim
$$
 \|v\|_\infty+[v]_h\lesssim1,\quad
 \|\nabla^j v\|_\infty\lesssim N^{j-h}\ (j=1,2),\quad
 [\nabla^2v]_\alpha\lesssim N^{2+\alpha-h}\quad(\alpha=1/2).
 \tag{1}
$$
In particular the reference exists on this time interval. Write $D=\partial_s+v\cdot\nabla$ and $Dv=-\nabla p$. On a bootstrap with fixed multiples of (1), the pressure blocks $p_l$ satisfy
$$
 \|p_l\|_\infty\lesssim
 \begin{cases}l^{-2h}&l\le N,\\
 N^{3+\alpha-2h}l^{-3-\alpha}&l>N .
 \end{cases}
 \tag{2}
$$
For the first estimate apply the localized pressure operator $(-\Delta)^{-1}\partial_i\partial_j$ to $v_i v_j$. Its contraction annihilates constant terms and terms with one constant vector and one solenoidal field. At each position subtract that position's velocity in both factors. Two Hölder increments give the result. Use zero mean pressure. For the second estimate use $-\Delta p=\operatorname{tr}((\nabla v)^2)$ and its $C^{1,\alpha}$ bound by (1) and interpolation. Thus $\|\nabla^j p\|_\infty\lesssim N^{j-2h}$ for $j=1,2,3$, and $[\nabla^3p]_\alpha\lesssim N^{3+\alpha-2h}$. For the last bound split differences at inverse separation and use $\min(2,C l|z|)$ on each block.

The initial estimates follow by smoothing. Along trajectories $v$ changes by $O(tN^{1-2h})$, and the source $\nabla p$ has $h$ seminorm $O(N^{1-h})$ by interpolation. For $\nabla v$ and $\nabla^2v$ the differentiated transport equations have sources bounded by $O(N^{2-2h})$ and $O(N^{3-2h})$ respectively, including the transport commutators. The last source has $\alpha$ seminorm $O(N^{3+\alpha-2h})$. A Hölder seminorm of exponent $\eta$ transported for time $t$ costs at most the factor $\exp(\eta t\sup\|\nabla v\|_\infty)$ on the initial value and integrated source, by the separation estimate for characteristics. Choosing the bootstrap constant first and then $c_h$ small gives strict improvement. This proves (1) by the classical local theorem for smooth periodic Euler and continuation under a bounded gradient integral. Equivalently, use the integer Sobolev energy estimate $\frac d{ds}\|v\|_{H^m}\le C_m\|\nabla v\|_\infty\|v\|_{H^m}$ for $m\ge4$.

## 3. Low quadratic observables have a smaller comparison error

We show, pathwise for $0\le s\le t$ and any fixed trigonometric polynomial $\psi$,
$$
 \|u-v\|_2\lesssim N^{-h},\quad
 |\langle\psi,u_i-v_i\rangle|+
 |\langle\psi,u_i u_j-v_i v_j\rangle|\lesssim_\psi N^{-2h}.
 \tag{3}
$$
Write $w=u-v$. Testing the weak equation against the smooth reference and combining the two energy relations gives
$$
 \tfrac12\|w(s)\|_2^2+\nu\int_0^s\|\nabla w\|_2^2
 \le \tfrac12\|a-b\|_2^2+
 \int_0^s\big(\|\nabla v\|_\infty\|w\|_2^2+\nu\|\Delta v\|_2\|w\|_2\big).
$$
The initial discrepancy is $O(N^{-h})$, $t\|\nabla v\|_\infty\lesssim1$, and $t\nu N^{2-h}\lesssim N^{-h}$. Gronwall gives the first assertion. Energy inequality from zero and weak continuity suffice for all terminal times.

For the cross term use $g=\mathbb P V$ with $V=\psi v_i e_j$. For a linear test take $V=\psi e_i$. For either choice both $g$ and $V$ have the block bounds
$$
 \|g_l\|_\infty+\|V_l\|_\infty\lesssim d_l,\qquad
 d_l=\begin{cases}l^{-h}&l\le N,\\ N^{2+\alpha-h}l^{-2-\alpha}&l>N.\end{cases}
$$
These imply the first three estimates in (1), including the $h$ seminorm by the low-high split for differences. We need
$$
 \|Dg\|_2+\|\mathbb P((\nabla v)^\top g)\|_2\lesssim N^{1-2h}.
 \tag{4}
$$
First, $DV$ costs $O(N^{1-2h})$ in $L^2$. For the localized commutator of transport with $\mathbb P_l$, the integrand at $x$ is, up to sign, the derivative of its kernel against $(v(y)-v(x))(V(y)-V(x))$, contracting the transport index. The second subtraction is valid by solenoidality of $v$. The cost is $O(l^{1-2h})$ up to $N$ and $O(l^{-1}N^{2-2h})$ thereafter. Sum and use the $L^2$ norm one of $\mathbb P$ on $DV$.

For the transpose term pair blocks of scales $l,m$. The output projector annihilates the gradient of $v_l\cdot g_m$. Hence the derivative can be put on the lower frequency, giving $O(\min(l,m)d_ld_m)$ in $L^2$. The sum is $O(N^{1-2h})$ since $h<1/2$. This proves (4). Using an unprojected product bound here would lose a power of $N$.

The weak difference equation now gives the integrated form of
$$
 \tfrac d{ds}\langle w,g\rangle=
 \langle w,Dg-(\nabla v)^\top g+\nu\Delta g\rangle
 +\langle w\otimes w,\nabla g\rangle-\nu\langle\nabla v,\nabla g\rangle.
$$
The first pairing permits projection. The full right side is $O(N^{1-3h})$ by (1), (4), $\nu\lesssim N^{-1-h}$ and $\|w\|_2\lesssim N^{-h}$. At zero the difference $a-b$ has no frequency below $N$, and the $L^2$ tail of $g(0)$ there is $O(N^{-h})$. Integrate and use the direct $O(N^{-2h})$ bound on the quadratic remainder $\psi w_iw_j$. This proves (3), including the endpoint $s=0$. In particular $|J(u(s))-J(v(s))|\lesssim N^{-2h}$.


## 4. Two time derivatives of a low stress

For fixed trigonometric $\psi$ define $Q=\langle\psi,v_i v_j\rangle$. We prove
$$
 |Q'|\lesssim L_h(N),\qquad |Q''|\lesssim N^{2-4h}.
 \tag{5}
$$
Differentiating an integral allows material differentiation of the integrand. The transport contribution with $D\psi=v\cdot\nabla\psi$ is bounded. Each other term pairs $\partial_i p$ with $V=\psi v_j$. For $l\le N$ the block contribution is at most $C l^{1-2h} l^{-h}$ by (2) and matching frequencies in $V$. For $l>N$ use (2) and $d_l$ for a summable tail $O(N^{1-3h})$. This proves the first bound. A linear low coefficient has bounded first derivative by the conservative equation. Its second derivative costs $O(L_h(N))$ by the first bound on $Q$ and the low-mode equation.

In $Q''$, terms with $D^2\psi$, $D\psi$ or two factors $Dv$ are bounded by $O(N^{2-4h})$ by (1)–(2). It remains to pair $V=\psi v_j$ with
$$
 D\partial_i p=\partial_i Dp-\partial_i v_k\,\partial_k p
$$
and the term with $i,j$ exchanged. An index $k$ repeated here is summed. For every dyadic pressure block,
$$
 \|Dp_l\|_\infty\lesssim
 \begin{cases}
 l^{-h}N^{1-2h}+l^{1-3h},&l\le N,\\
 l^{-1}N^{2-3h}+l^{-2}N^{3-3h},&l>N .
 \end{cases}
 \tag{6}
$$
Indeed at the evaluation point use the pressure kernel contracted with $(v(y)-v(x))^{\otimes2}$. Differentiate along $x$ and transport the integration variable by $v(y)$. Its volume element is unchanged. Two types of term arise. The kernel pairs an increment of $v$ with an increment of $Dv=-\nabla p$, bounded in supremum by $C N^{1-2h}$. A first kernel derivative pairs three increments of $v$. Use $|x-y|^h$ at low frequency and $C N^{1-h}|x-y|$ at high frequency for each velocity increment. This proves (6).

For $l>N$, $\langle\partial_i V,Dp_l\rangle$ and $\langle V,\partial_i v_k\,\partial_k p_l\rangle$ together sum to $O(N^{2-4h})$. For the former use (6) and $\|\nabla V\|_\infty\lesssim N^{1-h}$. For the latter integrate $\partial_k$ onto $V$ using $\partial_k v_k=0$, then sum $N^{2-2h}\|p_l\|_\infty$ using (2).

For $l\le N$, split $V$ at $C l$ with a sufficiently large fixed cutoff factor.
* In $\langle\partial_i V,Dp_l\rangle$ the low part costs at most $C l^{1-h}(l^{-h}N^{1-2h}+l^{1-3h})$. On the high part the contribution of $\partial_s p_l$ vanishes by frequency support. In the remaining $v\cdot\nabla p_l$ term, blocks of $V$ at $m>C l$ can only see $v$ at comparable frequencies. The sum is at most $C l^{1-2h}\sum_{m>C l}m d_m^2\lesssim l^{1-2h} N^{1-2h}$.
* In $\langle V,\partial_i v_k\,\partial_k p_l\rangle$ integrate $\partial_k$ onto the low $V$ as before. The remaining $\partial_i v_k$ may then be cut to frequencies $\le C' l$ by support, costing $O(l^{1-h})$. The total is $O(l^{2-4h})$. For high $V$ leave the derivatives in place and use the same comparable-frequency sum as above.

These sums over $l\le N$ are geometric since $h<1/2$. In particular no extra logarithm occurs in the second derivative at $h=1/3$. The smooth Euler reference justifies every differentiation before these uniform estimates are taken. This establishes (5).

## 5. The rule

Define $B(b)=-\mathbb P\operatorname{div}(b\otimes b)$. The quartic quantity
$$
 A_N(a)=\langle\nabla P B(b),b\otimes b\rangle+
 \langle\nabla P b,B(b)\otimes b+b\otimes B(b)\rangle,\qquad b=S_N a
$$
is the first Euler time derivative of $J$ on this start. The symbol $P$ here denotes the observed shell and $\mathbb P$ the solenoidal projector. By (5), $|A_N|\lesssim L_h(N)$ and $|d^2 J(v(s))/ds^2|\lesssim N^{2-4h}$. Apply (3) at zero and at $s$, and Taylor expand on the reference trajectory. For the entire interval $0\le s\le t$,
$$
 J(u(s))=J(a)+s A_N(a)+O(N^{-2h}+t^2 N^{2-4h})
         =J(a)+s A_N(a)+O(K^{-2h}).
 \tag{7}
$$
All quantities on the right are available at time zero. Take expectations. At order four retain both terms, at order three retain $J(a)$ and at order two use zero. The last rule uses $|J(u)|\lesssim\|u\|_2^3\lesssim1$ from the finite number of modes. Since $K^{-2h}=t K^{1-3h}$ these give the stated errors for $J$. Integrate the chosen prediction for $I$. For $E$ use the known initial shell energy and integrate the same rule with factor $\exp(-2\nu(t-s))$, adding $\exp(-2\nu t)E(a)$. No correlations at positive times are used.

This is a local-in-time prediction of fixed scales. The infinite hierarchy need not be continued using an assumption on the next unknown moment, and there is no guarantee that the initial increment bound still holds if one tries to restart the calculation at a later time.


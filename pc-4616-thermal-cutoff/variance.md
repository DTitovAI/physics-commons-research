# Resolved velocity variance from a fixed Hölder start

Denis Titov · 12 December 2026 · Part IV of [PC‑4616](README.md)

## 1. Result

Use [Part II](energy.md) with $3/4<\chi<11/12$, a fixed smooth-in-space continuous low-mode deterministic force and one fixed divergence-free $a=u_0\in C^s$, $0<s<1/2$. Fix a real solenoidal trigonometric polynomial $\phi$. For sufficiently small $t>0$,
$$
 \boxed{\quad
 \limsup_{R\to\infty}\ \sup_{0\le r\le t}
       \operatorname{Var}\langle u_R(r),\phi\rangle
       \le C_\phi\, t^{\,2(1+s)/(1-s)} .
 \quad}                                                        \tag{15}
$$
Constants also depend on $s$, bounds on the initial data, the force and the fixed box. At $s=1/3$ the right side is $C_\phi t^4$. For data in the closure of smooth functions in $C^s$ it can be replaced by $o(t^{2(1+s)/(1-s)})$ as $t\downarrow0$, as shown below. For a general $C^s$ bound no little-oh improvement is asserted.

The Reynolds limit is taken for fixed small time horizon first. We do not require convergence to an Euler law or regularity of $u_R$ uniform in $R$ beyond the estimates of Part II. This gives an upper envelope. It neither supplies a positive limiting variance nor forces it to vanish at fixed positive time.

The method adapts the [smooth comparison and weak stress test in my PC‑714 submission, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/ce4d0691581f4c962ad13de013e79be5b4379a7c/pc-714-critical-closure/upper.md). The additional issue is to justify energy comparison when the uncorrected thermal drift is divergent. Below the cutoff threshold Part II resolves this issue.

## 2. Deterministic reference and a relative energy bound

Let $N$ be dyadic, $S_N$ a smooth even low pass equal to 1 on frequencies up to $N$ and zero past $2N$. Use the smooth forced Euler reference $v$ with data $S_Na$. For $0\le r\le c N^{s-1}$ with sufficiently small fixed $c$ it has
$$
 \|v\|_{C^s}\le C,\qquad
 \|\nabla v\|_\infty\le C N^{1-s},\qquad
 \|\nabla p_v\|_\infty\le C N^{1-2s}.                            \tag{16}
$$
Here is a proof to specify the time dependence. Bootstrap the first two inequalities together with $\|\nabla^2v\|_\infty\le C N^{2-s}$ and $[\nabla^2v]_{1/2}\le C N^{5/2-s}$, initially true by smoothing. Use smooth dyadic convolution blocks at wave number $l=1,2,4,\ldots$. The kernel of a localized order-$j$ multiplier has absolute distance moment of order $\beta$ at most $C l^{j-\beta}$ by periodization and scaling of a rapidly decreasing kernel. For $l\le N$, localize $p_v=(-\Delta)^{-1}\partial_i\partial_j(v_i v_j)$. Subtract $v(x)$ in both factors under convolution, using incompressibility to kill the single-constant terms. Thus $\|(p_v)_l\|_\infty\le C l^{-2s}$. For $l>N$ use $-\Delta p_v=\operatorname{tr}((\nabla v)^2)$ and the bootstrap $C^{1,1/2}$ bound on this product. This gives $C N^{7/2-2s}l^{-7/2}$ for the pressure block. Summation gives $C N^{j-2s}$ for pressure derivatives $j=1,2,3$, and $C N^{7/2-2s}$ for the half-Hölder seminorm of the third derivative, splitting the increment sum at inverse distance. This uses $s<1/2$.

The material derivative $\mathcal Dv=f-\nabla p_v$ thus costs $C N^{1-2s}$ in supremum and $C N^{1-s}$ in $C^s$ by interpolation. The differentiated transport equations for the first and second derivatives have sources bounded respectively by $C N^{2-2s}$ and $C N^{3-2s}$. The last source has half-Hölder seminorm at most $C N^{7/2-2s}$ by the product rule. Transport multiplies seminorms by at most $\exp(CtN^{1-s})$ by following characteristics. Choosing the bootstrap constants first, then $c$ small, improves all four estimates. Smooth local existence continues through this interval by the usual integer Sobolev energy estimate with coefficient $C_m\|\nabla v\|_\infty$ at order $m\ge4$.

Now fix $N$ on that interval and write $w=u_R-v$. Combining (8) from Part II with the equation tested against $v$ and the Euler energy equality gives, uniformly up to time $t$,
$$
 \tfrac12\|w(r)\|_2^2
 \le\tfrac12\|w(0)\|_2^2+
 \int_0^r\|\nabla v\|_\infty\|w\|_2^2\,d\tau+\varepsilon_R,
 \qquad\|\varepsilon_R\|_{L^p(\Pr)}\to0                         \tag{17}
$$
for every fixed finite $p$. To verify this, in the full-space algebra the forcing cancels and the remaining convection is $-\int(w\otimes w):\nabla v$. The energy upper error is $G_T$. Testing the Galerkin weak equation uses $\Pi_\Lambda v$ and introduces an error at most $2T E_*\|\nabla(I-\Pi_\Lambda)v\|_\infty$ with the supremum also over time. It vanishes for the fixed smooth reference. Viscosity tested against $v$ costs at most $\nu T\sqrt{2E_*}\sup\|\Delta v\|_2$, and the scalar martingale has bracket bounded by $2\nu\theta\int\|\nabla v\|_2^2$. These terms tend to zero in the asserted norms by (7)–(8). This argument applies to any fixed smooth time-dependent solenoidal test. We have chosen $t$ small and then $N\asymp t^{-1/(1-s)}$ satisfying $t\le c N^{s-1}$, before taking $R\to\infty$.

Since $\|\Pi_\Lambda a-S_Na\|_2\le C N^{-s}$ for $\Lambda\ge2N$, Gronwall yields
$$
 \limsup_{R\to\infty}\left\|\sup_{r\le t}\|w(r)\|_2\right\|_{L^p(\Pr)}
 \le C_p N^{-s}.                                               \tag{18}
$$

## 3. Improving the error for a resolved test

Consider a fixed scalar trigonometric polynomial $\psi$, a coordinate vector $e_j$ and $V=\psi v_i e_j$, $g=\mathbb P V$, retaining the constant mode. Smooth dyadic blocks of $g,V,v$ are bounded by $C_\psi d_l$, where
$$
 d_l=\begin{cases}l^{-s}&l\le N,\\ N^{5/2-s}l^{-5/2}&l>N.\end{cases}
$$
These bounds follow from (16), its bootstrap estimates and the localized projector. In particular $\|\nabla g\|_\infty\le C_\psi N^{1-s}$. We also need
$$
 \|\mathcal Dg\|_2+\|\mathbb P[(\nabla v)^Tg]\|_2
 \le C_\psi N^{1-2s}.                                          \tag{19}
$$
For the first term $\mathbb P\mathcal D V$ has this bound from (16). For the commutator of transport with a localized projector, integrate by parts in the kernel. The integrand is a differentiated kernel against $v(y)-v(x)$ and $V(y)-V(x)$, up to sign, by solenoidality of the transport. Each scale costs at most $C_\psi\min(l^{1-2s},l^{-1}N^{2-2s})$, summable with the desired size. For the second term the output projection kills $\nabla(v_l\cdot g_m)$. The derivative in a pair of blocks can therefore be placed on the lower frequency. The sum of $\min(l,m)d_l d_m$ over dyadic pairs is $O(N^{1-2s})$ since $0<s<1/2$.

Testing the difference against $g$ gives, in integrated form up to the vanishing test errors of §2,
$$
 \frac d{dr}\langle w,g\rangle
 =\langle w,\mathcal D g-(\nabla v)^Tg\rangle+
               \langle w\otimes w,\nabla g\rangle .
$$
The first pairing allows projection. By (18)–(19), the time integral costs at most $C_\psi t N^{1-3s}\lesssim_\psi N^{-2s}$ in limiting $L^2(\Pr)$, also for its time supremum. The initial difference has no modes below $N$ and $\|g(0)_{\ge N}\|_2\lesssim_\psi N^{-s}$ by summing the dyadic tail. The initial pairing therefore costs at most $C_\psi N^{-2s}$. Expanding $u_R\otimes u_R-v\otimes v$ and using (18) for its quadratic remainder proves
$$
 \limsup_{R\to\infty}\left\|\sup_{r\le t}
     |\langle\psi,(u_R)_i(u_R)_j-v_i v_j\rangle|\right\|_{L^2(\Pr)}
 \le C_\psi N^{-2s}.                                           \tag{20}
$$
Finally test the velocity equation against $\phi$. The initial difference for this fixed test vanishes for large $N$. Integrating (20) against its fixed gradient gives error $C_\phi tN^{-2s}$ in limiting $L^2(\Pr)$ relative to a deterministic reference. Squaring proves (15). For data approximable in $C^s$ by smooth fields, $\|(I-S_N)a\|_2=o(N^{-s})$ by approximation, so (18) is little-oh after the inner limit. Each term in (20) then gains a little-oh, which proves the stated refinement.

## 4. A fixed critical example for which all fixed-time randomness disappears

Let $K_1=4$, $K_{j+1}=2^{K_j}$, $f=0$, and use
$$
 a(x)=e_1\sum_{j\ge1}K_j^{-1/3}\sin(K_jx_2).
$$
This deterministic shear belongs to $C^{1/3}$ by splitting the geometric sums of increments at inverse distance. It is outside the little Hölder class at that exponent and outside $C^{1/3+\epsilon}$ for every $\epsilon>0$: the Fourier coefficient of the increment under shift $\pi/K_j$ has modulus $K_j^{-1/3}$. Yet for every **fixed** $T$ and $3/4<\chi<11/12$,
$$
 \lim_{R\to\infty}\mathbb E\sup_{0\le r\le T}
                    \|u_R(r)-a\|_2^2=0 .                       \tag{21}
$$
Indeed truncate the shear at $K_j$. This is an exact steady Euler reference $v_j$ for all times, with gradient at most $C K_j^{2/3}$. Apply (17) directly at fixed $j$ and send $R$ to infinity. The squared error to $v_j$ in the limit superior is at most $C K_{j+1}^{-2/3}\exp(C T K_j^{2/3})$, tending to zero as $j\to\infty$. The deterministic tail also vanishes. This proves (21) even with thermal noise in all retained solenoidal coordinates.

The example tests the hypothesis of critical Hölder roughness alone. It has large spectral gaps and no positive turbulent cascade. It does not realize a separate assumption of positive net turbulent dissipation or exclude spontaneous stochasticity for a genuinely turbulent start. The general positive-variance question is open.

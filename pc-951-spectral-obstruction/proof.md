# A logarithmic obstruction to sustained dissipation near planar transport

Denis Titov · Independent researcher · PC-951 · written partial result

## 1. What can be read from the horizontal energy spectrum?

Use the [PC-951 setting](https://openrsi.foundation/openrsi-physics/#commons/p/PC-951) on a fixed cubic torus, rescaled to period $2\pi$, with normalized spatial integrals. Write the coordinates as $(x,y,z)$, $h=(x,y)$. Fix $0<\nu\le1$, and let $v$ be any mean-zero Leray–Hopf solution for a steady force supported on $0<|k|\le K$, $K\ge1$. Absorb gradients in the pressure. Write $[g]$ for $\limsup_{T\to\infty} T^{-1}\int_0^T g(t)\,dt$. Assume $[\|v\|_2^2]\le U^2$ uniformly. Define

$$
 a=\langle v_h\rangle_z,\qquad w=\langle v_3\rangle_z,\qquad
 \delta^2=[\|v_h-a\|_2^2],\qquad D=[(f,v)].
$$

Here $\langle\cdot\rangle_z$ is the vertical average. The mean work $D$ controls the long-time viscous loss. It also measures the total loss including the energy-balance defect in the sense specified below. Introduce the observable

$$
 H_N=\left[\sum_{k\in\mathbb Z^2}\min(|k|^2,N^2)|\widehat a(k)|^2
       + N^2\|v_h-a\|_2^2\right]. \tag{1}
$$

One needs the total horizontal energy and finitely many planar modes to compute the expression inside the brackets. The third velocity component can carry order-one energy, including energy outside the plane. [Part III](window.md) treats finite windows, observation error and net transfer across cutoffs.

**Theorem 1.** There is a constant $C=C(K,U)$ such that for every sufficiently large dyadic $N$ and every $A>0$,

$$
 D\le C\left[
 \frac{\nu N^2}{n}+\frac{\sqrt{H_N}}{N}+\frac1A+
 A\left(\frac{H_N}{n}+\sqrt{\frac{H_N}{n}}\right)\right],
 \qquad n=\log_2 N . \tag{2}
$$

In particular, for any $d>0$, if $D\ge d$ then

$$
 H_N\ge c(d,K,U)\log N
 \quad\text{for every dyadic }N_0(d,K,U)\le N\le \nu^{-1/2}. \tag{3}
$$

Here and throughout, bounds on gradients are spatial. The coordinate axes can be permuted. For a sequence with $\delta\to0$, positive sustained loss therefore requires

$$
 [\|\nabla_h a\|_2^2]\ \gtrsim_{d,K,U}\
 \log\frac{1}{\delta+\sqrt\nu} . \tag{4}
$$

Thus even arbitrarily rough third components cannot by themselves sustain the required loss when the horizontal motion approaches a planar flow of bounded mean enstrophy. No time-uniform speed bound independent of viscosity, high time moments, or gradient control of the three-dimensional error is imposed. [The second part](shear.md) gives an algebraic bound near a fixed shear and an example attaining its viscosity exponent.

### Energy and force conventions

For each fixed viscosity the energy inequality and Poincaré inequality give an essentially bounded $L^2$ norm on the half-line, allowed to depend on $\nu$. All endpoint terms from finite-mode tests consequently vanish after long-time averaging. Testing against $f$ gives

$$
 \|f\|_2^2\le C_K\|f\|_2(U^2+\nu U)
$$

by $\|\nabla f\|_\infty+\|\Delta f\|_2\le C_K\|f\|_2$. This is why no uniform force amplitude has to be postulated. The work of the modes with $k_z\ne0$ has absolute time average at most $C\delta$, since on the forced ball
$|\widehat v_3(k)|\le K|\widehat v_h(k)|$ for those modes. Here and below $C$ can increase from line to line.

The integrated global energy inequality yields $\nu[\|\nabla v\|_2^2]\le D$. For the loss including the Duchon–Robert distribution, spatial integration of the defining local balance on the torus gives the time distribution $(f,v)-\partial_t\|v\|_2^2/2$ for the sum of viscous and defect terms. This sum has the same long-time upper average as work, using Lebesgue endpoints or smooth time cutoffs with bounded total variation and bounded-width ramps. The energy inequality makes the spatially integrated defect a nonnegative measure. No local sign assumption or separate energy equality is used.

## 2. Two scale sums

All operators in this section act on the two-dimensional torus. Fix a real smooth even cutoff $\chi$, equal to one on the unit ball, supported in $|\xi|\le2$, with $0\le\chi\le1$. Let $J_j=\chi(2^{-j}D_h)$ denote the Fourier multiplier at $L=2^j$. Its kernel $G_j$ is the periodization of a rescaled Schwartz function. Thus $\|\nabla G_j\|_1\lesssim L$, $\|\nabla G_j\|_2\lesssim L^2$, and its absolute derivative has first spatial moment bounded independently of $j\ge0$. For a solenoidal planar $b$ define

$$
 C_j(b,g)=b\cdot\nabla J_j g-J_j(b\cdot\nabla g).
$$

For any interval of $m$ nonnegative indices,

$$
 \sum_j\|C_j(b,b)\|_2\lesssim\|\nabla b\|_2^2,\qquad
 \sum_j\|C_j(b,g)\|_1\lesssim \sqrt m\,\|\nabla b\|_2\|g\|_2. \tag{5}
$$

For the first inequality write the commutator as the integral of
$\nabla G_j(y)\cdot(b(x)-b(x-y))(b(x-y)-b(x))$. Subtracting the last constant uses $\operatorname{div} b=0$. Decompose into disjoint shells $2^\ell\le|k|<2^{\ell+1}$, $\ell\ge0$, omitting constants. The $L^4$ norm of a shell difference is at most

$$
 C 2^{\ell/2}\min(1,2^\ell |y|)\|b_\ell\|_2 .
$$

Indeed counting modes gives the $L^\infty$ bound and interpolation gives $L^4$, also for the differentiated shell. Minkowski in the weighted $L^2(|\nabla G_j|dy)$ norm, using the zeroth and second moments of that measure, now bounds $\|C_j(b,b)\|_2^{1/2}$ by

$$
 C\sum_\ell 2^{-|\ell-j|/2} 2^\ell\|b_\ell\|_2 .
$$

Squaring and summing proves the first assertion by the summable convolution kernel.

For the second inequality, use the same difference identity with $g$ in the last factor. For $\ell\le j+2$ the shell $g_\ell$ costs at most $C2^{\ell-j}\|\nabla b\|_2\|g_\ell\|_2$ by the second moment of $|\nabla G_j|$. For $\ell>j+2$, $J_j g_\ell=0$. In $J_j\operatorname{div}(b g_\ell)$ only $b$ at frequencies at least $2^{\ell-1}$ can contribute, so this shell costs at most $C2^{j-\ell}\|\nabla b\|_2\|g_\ell\|_2$. Convolution in the indices followed by Cauchy–Schwarz over the $m$ outputs proves (5). These arguments pass from polynomials by the indicated norm bounds.
## 3. Proof of Theorem 1

Set $b=P_{\le N} a$ by sharp planar Fourier projection. Put
$X^2=\sum\min(|k|^2,N^2)|\widehat a(k)|^2+N^2\|v_h-a\|_2^2$ at each time. Then $\|\nabla b\|_2\le X$ and $\|v_h-b\|_2\le X/N$. Use all $j$ with $K\le L=2^j\le N/8$, so $m$ is comparable to $n$ and $J_j a=J_j b$.

The averaged horizontal flux is
$\langle v_h\otimes v_h\rangle_z=a\otimes a+\langle(v_h-a)\otimes(v_h-a)\rangle_z$.
After $J_j$ we can write it as $J_j(b\otimes b+E_h)$ with
$\|E_h\|_1\lesssim X^2/N^2$. Indeed in the cross terms of $a-b$ with $b$, the part of $b$ below $N/2$ gives frequencies greater than $N/2$, killed by $J_j$. The remainder of $b$ has norm at most $2X/N$. For the vertical flux the exact formula is $b w+E_v$ with
$\|E_v\|_1\le X\|v\|_2/N$ by taking the vertical mean of $(v_h-b)v_3$.

Write $a_j=J_j a$, $w_j=J_j w$ and $F=\langle f\rangle_z$. The projected equations for $(q,g,F_0,E)=(a_j,b,F_h,E_h)$ or $(w_j,w,F_3,E_v)$ are

$$
 \partial_t q + b\cdot\nabla q
 =\nu\Delta q+ F_0 + C_j(b,g)-J_j\operatorname{div}_h E
 \quad\text{up to a horizontal pressure gradient for }a_j .
$$

All time derivatives of the filtered fields are locally integrable in their finite-dimensional ranges, by the weak equations (using the planar solenoidal projection for the first one). Test the first equation with
$a_j\min(1,A/\|a_j\|_2)$, the second with $w_j\min(1,A/|w_j|)$ pointwise, defining both as zero at zero. These are derivatives of the quadratic energy clipped to linear growth beyond $A$, respectively in the Hilbert norm and in the scalar argument before integration. The advective terms integrate to zero, and the radial horizontal test kills the pressure. Each viscous term costs at most $C\nu L^2\|v\|_2^2$ in absolute value by the Fourier support. The change from unclipped forced work is bounded by $C\|v\|_2^2/A$, since $J_j F=F$ and $\|F\|_\infty\le C$.

The horizontal flux error contributes at most $C A L^2 X^2/N^2$ by convolution into $L^2$. The vertical error contributes at most $C A L X\|v\|_2/N$ by convolution into $L^1$. Average over $j$ and time. The geometric sums give a viscous cost $C\nu N^2/n$ and a flux error $C A (H_N+\sqrt{H_N})/n$. The commutators in (5), paired with the tests of norm at most $A$ in $L^2$ and $L^\infty$ respectively, cost at most $C A(H_N/n+\sqrt{H_N/n})$ after the two averages. Adding back the unobserved forced work, bounded by $C\delta\le C\sqrt{H_N}/N$, proves (2). No time limit was interchanged with an infinite sum of scales.

For $H_N/n\le1$ choose $A=(H_N/n)^{-1/4}$ (send $A$ to infinity if $H_N=0$). For $\nu N^2\le1$ this gives $D\le C(n^{-1}+(H_N/n)^{1/4})$. If $H_N/n>1$ the desired lower bound already holds. This proves (3). For (4) take the largest dyadic $N\le(\delta+\sqrt\nu)^{-1}$ and use $H_N\le[\|\nabla a\|_2^2]+1$.

### A consequence involving only a prescribed horizontal shear subspace

Suppose $v_h$ is approximated in long-time rms to error $e$ by an arbitrary time-dependent planar divergence-free $b_0(t)$ with $[\|\nabla b_0\|_2^2]\le M^2$. Directly from (1), $H_N\le 2M^2+2N^2 e^2$ by orthogonality of the vertical mean and fluctuations. Thus choosing $N$ of size $(e+\sqrt\nu)^{-1}$ yields $D=O_{K,U,M}((\log(1/(e+\sqrt\nu)))^{-1/4})$ as the sum tends to zero. A bounded-band horizontal shear whose coefficients vary arbitrarily with time is one example. For a fixed-in-time shear one can do substantially better by averaging **before** testing, as follows in [Part II](shear.md).

# An inertial graph for the weakly filtered advected velocity on the square torus

Denis Titov (DTitovAI), Independent researcher

## 1. Statement

Use the real space $H$ of mean-zero solenoidal velocities in normalized $L^2$ on the $2\pi$ square torus. Write $A=-\Delta$, $\Pi$ for solenoidal projection removing the mean, and $\|u\|_s^2=\sum_{k\ne0}|k|^{2s}|u_k|^2$, with $\|\cdot\|=\|\cdot\|_0$. Let $a,\nu>0$, $g\in H$ time independent, and
$$
 G=(1+aA)^{-\delta},\qquad
 u_t+\nu Au+\Pi[(u\cdot\nabla)Gu]=g.                 \tag{1}
$$

**Theorem.** For every $1/4<\delta<1/2$ there is a prepared equation on $H$ agreeing with (1) on a closed bounded positively invariant absorbing set via the identity. It has a finite-dimensional invariant Lipschitz graph over low Fourier modes. Every prepared trajectory is tracked by a graph trajectory exponentially in $H$. The same tracking holds after absorption for (1), with a graph trajectory defined for all times. The graph dynamics reduce to a globally Lipschitz finite-dimensional ODE.

A companion result holds for the different multiplier $G=(1+aA)^{-1/4}[\ln(e+A)]^{-p}$ for any $p>1/2$. This auxiliary case does **not** include the pure power at $1/4$. Section 6 gives a lower bound showing why the contraction used here cannot in general reach or cross that power.

The [PC-13299 question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13299) asks about the entire open interval $(0,1/2)$. See [Kostianko, Li, Sun and Zelik, §7.3, (7.14)–(7.16)](https://arxiv.org/abs/2006.15663) for the related family and open regime, and [Abu Hamed, Guo and Titi](https://arxiv.org/abs/1409.4810) for stronger regularization. [Guo](https://arxiv.org/abs/2401.14642) concerns hyperviscosity. Here the dissipation is ordinary. We adapt the paired Fourier estimate and trajectory construction of our [PC-2430 submission #664](https://github.com/OpenRSI-Foundation/physics-commons/issues/664), specifically its [cut](https://github.com/DTitovAI/physics-commons-research/blob/96c5651c421b62a63002f1a1fcaa3c2fcaa70f84/pc-2430-paired-cut/proof.md) and [graph argument](https://github.com/DTitovAI/physics-commons-research/blob/96c5651c421b62a63002f1a1fcaa3c2fcaa70f84/pc-2430-paired-cut/graph.md). New ingredients here include the preparation with a stationary lift for rough forcing, an asymmetric multiplier bound, a sharper cut estimate and the shear obstruction.

## 2. Absorption and the stationary lift

Write $G_k$ for the positive symbol and $m(k)=|k|G_k$. In both cases $G_k\le1$ and $m(k)\le C |k|^{1/2}$. We give details because the usual cancellation against the unfiltered velocity cannot be assumed.

On spectral Galerkin systems test first with $Gu$. Transport cancels by incompressibility. Poincaré and Young give
$$
 \frac{d}{dt}\|G^{1/2}u\|^2+\nu\|G^{1/2}u\|_1^2
 \le C_\nu\|g\|^2.
$$
Thus the filtered energy is eventually bounded and the dissipation is bounded in integral on every subsequent unit interval. This controls the unit integrals of $\|u\|^2$ because $\inf_{k\ne0}|k|^2G_k>0$. For the unfiltered energy use
$$
 |((u\cdot\nabla)Gu,u)|\le \|u\|_{L^4}^2\|\nabla Gu\|_{L^2}
 \le C\|u\|\|u\|_1\|G^{1/2}u\|_1.
$$
Hence $(\|u\|^2)'+\nu\|u\|_1^2\le C\|G^{1/2}u\|_1^2\|u\|^2+C_g$. Starting at a point of at most average energy in the preceding unit interval and using Gronwall gives an absorbing $H$ bound and then bounded unit integrals of $\|u\|_1^2$. All bounds are uniform after an entry time depending on the initial bounded set. On any finite interval the same first two estimates starting at time zero give $L^\infty H\cap L^2 H^1$ bounds.

For completeness $u$ and $Gu$ are bounded in $L^4_tL^4_x$ there by interpolation. Writing transport as a divergence bounds $u_t$ in $L^2 H^{-1}$. Finite Fourier modes are equicontinuous, and the $L^2 H$ tail is uniformly small by the $H^1$ bound. Subsequence convergence strongly in $L^2 H$ passes the products distributionally and gives the energy-class solution with continuous $H$ trace by the Hilbert triple identity. For $w=u-v$ the two difference terms tested against $w$ are bounded by
$$
 C\|u\|_1\|w\|\|w\|_1+
 C\|v\|_{L^4}\|w\|^{1/2}\|w\|_1^{3/2}.
$$
Absorption and Gronwall with coefficient $C_\nu(\|u\|_1^2+\|v\|_{L^4}^4)$ give uniqueness and continuous dependence.

Since $H^{1/2}\subset L^4$ in two dimensions,
$$
 \|\Pi[(u\cdot\nabla)Gu]\|\le C\|u\|_1^2.
$$
Testing with $Au$ now gives $Y'+\nu\|u\|_2^2\le CY^2+C_g$ for $Y=\|u\|_1^2$. Use the preceding unit integral of $Y$ both to start at a bounded point and to integrate the coefficient $CY$ in Gronwall. This gives an eventual uniform $H^1$ bound. This step also holds on Galerkin systems and passes by lower semicontinuity.

The mild equation over one unit of time gives an eventual $H^{7/4}$ bound, since smoothing from $H$ costs at most $Ct^{-7/8}$. Then $\nabla Gu$ is bounded in $H^{5/4}$, so the transport is bounded in $H^1$ by Sobolev multiplication (both factors are bounded in the algebra $H^{5/4}$). Subtract
$$
 l=(\nu A)^{-1}g\in H^2 .
$$
The equation for $u-l$ has just the transport as source. The same integrable kernel gives $\|u-l\|_{11/4}\le R$ eventually. Subtracting $l$ avoids assuming a high Sobolev bound on the force. For an absorbing $H$ ball $B$, choose $T$ large enough for this estimate along all its images after $T$. The $H$ closure of $\bigcup_{t\ge T} S_{\rm orig}(t)B$ is positively invariant and absorbing by continuity and the semigroup property. The estimate survives closure.

## 3. Preparation

For each nonzero mode let $W(u)_k$ be metric projection of $u_k$ to the ball centered at zero of radius
$$
 a_k=|l_k|+R|k|^{-11/4}.
$$
Increase $R$ to be positive if necessary. Use zero mean and preserve conjugate symmetry and solenoidality. We have $\sum_k(1+|k|^{1/2})a_k<\infty$, for the lift by Cauchy–Schwarz with $\|l\|_2$ and $\sum |k|^{-3}<\infty$. The projection is the identity on the absorbing set and each coefficient map is nonexpansive.

Put $N(u)=\Pi[(W(u)\cdot\nabla)GW(u)]$. For $h=u-v$, expanding the two differences gives
$$
 |(N(u)-N(v))_j|
 \le\sum_{k+\ell=j}a_\ell [m(k)+m(\ell)]|h_k| .    \tag{2}
$$
All three indices are nonzero. The first weight occurs when the filtered factor changes, the second when the advecting factor changes. By $|k|^{1/2}\le |j|^{1/2}+|\ell|^{1/2}$ and convolution, $N:H\to H^{-1/2}$ is globally Lipschitz. It is uniformly bounded even in $H$ by the two summable envelopes. The prepared equation $u_t+\nu Au=g-N(u)$ is globally well posed in $H$ by mild iteration with kernel $Ct^{-1/4}$. Its solutions have finite $L^2H^1$ energy on compact intervals by the linear energy inequality. Agreement with (1) on the absorbing set now follows by uniqueness, with an isometric embedding.

## 4. A single cut controlling all shifts

Take integer $X$ large, and choose uniformly among the $X$ half-integers $L$ between $X$ and $2X$. Set
$$
 d_k=\big||k|^2-L\big|,\quad D_k=\nu d_k,\qquad
 B_\ell(L)=\sup_{j=k+\ell}\frac{m(k)+m(\ell)}{\sqrt{D_kD_j}} .
$$

**Near pairs.** Restrict to $|k|,|j|\le2\sqrt X$. For a fixed pair put $a'=|k|^2$, $b'=|j|^2$, $h=|a'-b'|$. If $(d_kd_j)^{-1/2}>t$, then
$$
 \min(d_k,d_j)<\frac{2}{t^2\max(1,h)} .
$$
Indeed the larger distance is at least $\max(1,h)/2$. The number of half-integers satisfying this necessary condition is at most $C/(t^2(1+h))$, since an interval of radius less than $1/2$ around an integer is empty of half-integers. For a fixed signed difference $b'-a'=2k\cdot\ell+|\ell|^2$ there are at most $4\sqrt X+1$ choices of $k$ in the disk, by fixing one coordinate and solving for the other. This uses $\ell\ne0$.

Thus for $Z_\ell=\sup_{\rm near}(d_kd_j)^{-1/2}$ (zero for no pairs), a union bound over signed differences between $-4X$ and $4X$ gives
$$
 \Pr(Z_\ell>t)\le\min\{1,CX^{-1/2}\ln(2X)t^{-2}\}.
$$
Integration in $t$ gives $\mathbb E Z_\ell\le C X^{-1/4}\sqrt{\ln(2X)}$, uniformly in the shift. For the power filter $m(k)\le C|k|^{1-2\delta}$, so the near numerator is at most $C X^{1/2-\delta}$ since $|\ell|\le4\sqrt X$. For the logarithmic filter it is bounded by $C X^{1/4}(\ln X)^{-p}$ since the corresponding scalar envelope is eventually increasing.

**Far pairs.** If $M=\max(|j|,|k|)>2\sqrt X$, the distance of the larger mode is at least $M^2/2$ and the other distance at least $1/2$. The numerator is at most $C M^{1/2}$ using $|\ell|\le2M$. The quotient is therefore at most $C\nu^{-1} X^{-1/4}$.

Summing nonnegative terms and choosing one cut no worse than the mean yields
$$
 \eta=\sum_{\ell\ne0}a_\ell B_\ell(L)
 \le C\nu^{-1}\Big(\sum_\ell a_\ell\Big)
 \left[X^{-1/4}+
 \begin{cases}
 X^{1/4-\delta}\sqrt{\ln(2X)}, &\text{power},\\
 (\ln X)^{1/2-p}, &\text{logarithmic}.
 \end{cases}\right]
$$
Here constants can depend on the filter. Choose $X$ and this cut so $\eta<1/2$. Apply the triangle inequality in $\ell^2$ one shift at a time in (2), inserting $D_k^{1/2}|h_k|$. This gives
$$
 \|D^{-1/2}(N(u)-N(v))\|\le\eta\|D^{1/2}(u-v)\| .    \tag{3}
$$
For the chosen cut $D^{1/2}$ defines an equivalent $H^1$ norm. Its equivalence constants need not be uniform in the cut.

## 5. Graph and tracking

Let $P$ project to $|k|^2<L$, $Q=I-P$, $B=\nu A$, $\theta=\nu L$. Define trajectory norms $\mathcal X,\mathcal Y$ by the $L^2(\mathbb R,dt;H)$ norms of $e^{\theta t}D^{1/2}w$ and $e^{\theta t}D^{-1/2}f$, respectively. Use a minus subscript for restriction to the past. The whole-line inverse of $\partial_t+B$ is
$$
 (Tf)(t)=\int_{-\infty}^t e^{-B(t-s)}Qf(s)\,ds
          -\int_t^\infty e^{-B(t-s)}Pf(s)\,ds.
$$
After weighting, the one-sided scalar kernels have $L^1$ norm $1/D_k$ and $L^2$ norm $1/\sqrt{2D_k}$. Young's inequality and Cauchy–Schwarz mode by mode give
$$
 \|Tf\|_{\mathcal X}\le\|f\|_{\mathcal Y},\qquad
 \sup_t e^{\theta t}\|(Tf)(t)\|\le\|f\|_{\mathcal Y}/\sqrt2 .
$$
The traces are continuous by approximation. The only homogeneous solutions of finite past norm are $e^{-Bt}p_0$ for $p_0\in PH$, of norm $\|p_0\|/\sqrt2$, as follows by integrating each mode.

Given $p_0$ solve on $t\le0$
$$
 w=e^{-Bt}p_0+T[{\bf1}_{s<0}(g-N(w))] .
$$
The fixed forcing has finite past norm in $\mathcal Y$ and (3) gives contraction by $\eta$. The trace has $Pw(0)=p_0$. All finite-norm past solutions have this representation by subtraction and the homogeneous characterization. They satisfy the mild equation on finite intervals by the mode formulas. Thus $\Phi(p_0)=Qw(0)$ has Lipschitz constant at most $\lambda=\eta/[2(1-\eta)]$, by first bounding past differences by $\|\Delta p_0\|/[\sqrt2(1-\eta)]$ and then taking the high trace. Extending forward and translating by any finite time preserves finite past norm by local energy bounds. Hence the graph is invariant in both directions. On it $\dot p_0=-Bp_0+Pg-PN(p_0+\Phi(p_0))$ is globally Lipschitz since $P$ has finite rank on Fourier modes.

For any prepared solution $u$ on the future use the past $w$ with low trace $Pu(0)$. Write $c=u(0)-w(0)\in QH$ and $z=w$ on the past, $z=u$ on the future. Solve on the line
$$
 y=-{\bf1}_{t>0} e^{-Bt}c+T[N(z)-N(z+y)] .
$$
The first term has norm $\|c\|/\sqrt2$ in $\mathcal X$. The second contracts by (3) and vanishes at $y=0$, even when $z$ has infinite future norm. Thus $\|y\|_{\mathcal X}\le\|c\|/[\sqrt2(1-\eta)]$. The jump $-c$ makes $v=z+y$ continuous at zero and a global solution, on the graph by its past. For $t\ge0$ the trace estimate gives
$$
 \|u(t)-v(t)\|\le(1+\lambda)e^{-\theta t}\|Qu(0)-\Phi(Pu(0))\| .
$$
The last norm is at most $\sqrt{1+\lambda^2}$ times the distance to the graph by comparison with any graph point. For (1) apply this at entry to the agreement set, extend the graph trajectory backwards and increase the prefactor for the initial compact interval. No invariance of the entire graph under the unprepared equation outside that set is asserted.

## 6. Why the pure critical exponent is different for this estimate

Consider $0<\delta\le1/4$ and the smooth shear $U=M_0 e_2\cos x_1$, $g=\nu U$. It is stationary and $l=U$. Consider any coefficient clipping as in Section 3 with positive slack on every mode about $U$. For large half-integer $L$ choose
$$
 y=\lfloor\sqrt L\rfloor,\quad x=\lfloor\sqrt{L-y^2}\rfloor,\quad
 k=(x,y),\quad j=(x+1,y).
$$
The cut lies between the two squared lengths. Both distances are at most $2x+1\le C L^{1/4}$. Perturb by an arbitrarily small real mode pair at $\pm k$ with unit polarization $k^\perp/|k|$. The clipping is inactive for this variation. At $j$ the derivative of $(U\cdot\nabla)Gh$ followed by projection has modulus
$$
 (M_0/2)y G_k |h_k|\,\frac{|j\cdot k|}{|j||k|},
$$
where the last factor tends to one. The term $(h\cdot\nabla)GU$ costs at most $(M_0/2)G_{e_1}|h_k|$. Therefore even using just this output and its conjugate the ratio of the two norms in (3) is at least
$$
 c_{a,\delta}(M_0/\nu)L^{1/4-\delta}
$$
for all sufficiently large cuts. Below the threshold it grows without bound. At the threshold a large shear prevents a contraction for all large cuts. This obstructs this particular weighted estimate with locally inactive preparation. It gives no nonexistence theorem for manifolds or other preparations. Neither the underlying two-dimensional unfiltered problem nor any three-dimensional problem is settled here.

# A divergent sum of comparison times for inviscid selection

Denis Titov (Independent researcher) · [PC-952](https://openrsi.foundation/openrsi-physics/#commons/p/PC-952) · 13 December 2026

## 1. Criterion

Consider the unforced incompressible equations on the unit flat three-torus and fix $T>0$. All norms without indices below are spatial $L^2$. Let $f$ be solenoidal in $L^2$. Suppose $a_j$, $j\ge1$, are smooth solenoidal trajectories on $[0,T]$, $\delta_0>0$, $0<4\delta_j\le\delta_{j-1}$, and $L_j\ge1$. Write $\mathbb P$ for the Leray projector. Assume

$$
\begin{aligned}
 &a_j(0)\to f,\quad
 \sup_{[0,T]}\|a_{j+1}-a_j\|\le\delta_j,\quad
 \int_0^T\|\partial_t a_j+\mathbb P\operatorname{div}(a_j\otimes a_j)\|\,dt\le\delta_j,\\
 &-\operatorname{sym}\nabla a_j(t,x)\preceq L_j I,\quad
 \sum_{j=1}^\infty \frac{\log(\delta_{j-1}/\delta_j)}{L_j}=\infty .
\end{aligned} \tag{1}
$$

**Theorem.** The $a_j$ converge in $C_t L^2$ to an energy-conserving Euler solution $v$ with datum $f$. For every $\nu\downarrow0$, every $f^\nu\to f$ strongly in $L^2$ and every associated choice of Leray–Hopf solutions $u^\nu$,
$$
 \sup_{0\le t\le T}\|u^\nu(t)-v(t)\|\longrightarrow0,\qquad
 \nu\int_0^T\|\nabla u^\nu\|^2\,dt\longrightarrow0. \tag{2}
$$
Moreover $v$ is the only weakly continuous distributional Euler solution with datum $f$ satisfying the global kinetic energy bound from time zero. In particular every vanishing-viscosity limit in the sense of PC-952 exists along the whole family and agrees with $v$ for these data. The [example](cells.md) satisfies (1) but fails the exponential ball test (27) of [Lanthaler, Mishra and Parés-Pulido](https://arxiv.org/pdf/1909.06615) on every positive horizon.

There is also a finite estimate. Define
$$
 h_j=L_j^{-1}\log\frac{\delta_{j-1}}{2\delta_j},\qquad
 B_N=1+\max_{1\le j\le N}\int_0^T\|\Delta a_j\|\,dt.
$$
If $1\le m\le N$, $\sum_{j=m}^N h_j\ge T$, $\|f^\nu-f\|\le\delta_N$ and $\nu B_N\le\delta_N$, the first error in (2) is at most $4\delta_{m-1}$. All parameters here are available from the trials. This can be expensive for a very rough datum.

## 2. Comparison without restarting the energy inequality

The series of successive differences gives a uniform limit $v$ with $\|a_j-v\|_{C_tL^2}\le(4/3)\delta_j$. Products converge in $C_tL^1$ by Cauchy–Schwarz, so the residuals give the weak Euler equation, including its initial trace. Each trial changes its squared norm by at most $2\sup_t\|a_j(t)\|\delta_j$ by integration by parts. Hence $\|v(t)\|=\|f\|$.

Use weakly continuous representatives. For a Leray–Hopf solution $u$ set
$$
 E(t)=\|u(0)\|^2-2\nu\int_0^t\|\nabla u\|^2,\qquad
 d_a(t)^2=E(t)-2\langle u(t),a(t)\rangle+\|a(t)\|^2 .
$$
The energy inequality from zero implies $E(t)\ge\|u(t)\|^2$ for all times by weak continuity. At $\nu=0$ for the Euler comparison use $E(t)=\|u(0)\|^2$ and omit all viscous terms. Thus $d_a$ is the norm of $(u-a,\sqrt{E-\|u\|^2})$ in a direct sum. In particular at a change from $a$ to $b$,
$$
 \|u-a\|\le d_a,\qquad d_b(t)\le d_a(t)+\|a(t)-b(t)\|. \tag{3}
$$
The second coordinate is the same for both comparisons.

On a smooth trial interval the square $d_a^2$ is absolutely continuous by testing the weak equation against $a$. With $w=u-a$ and $R_a=\partial_ta+\mathbb P\operatorname{div}(a\otimes a)$,
$$
 \tfrac12(d_a^2)'=-\nu\|\nabla w\|^2
 -\int w\cdot(\nabla a)w-\langle w,R_a-\nu\Delta a\rangle .
$$
Indeed the pure $a$ convection integrates to zero and the mixed term with $w\cdot\nabla|a|^2$ does also. The viscous terms before completing the square are $-\nu\|\nabla u\|^2+\nu\langle\nabla u,\nabla a\rangle$. For the Euler case this computation needs no derivative of $u$. By the one-sided matrix bound on $a_j$, differentiation of $\sqrt{d_{a_j}^2+\epsilon^2}$, scalar comparison and $\epsilon\downarrow0$ give for all $s\le t$
$$
 d_{a_j}(t)\le e^{L_j(t-s)}
 \left(d_{a_j}(s)+\int_s^t\big(\|R_{a_j}\|+\nu\|\Delta a_j\|\big)\,d\tau\right). \tag{4}
$$
Only one energy budget starting at zero was used. In particular, the switch times need not be regular times for $u$.

## 3. Choosing a finite chain

Since each ratio is at least four, $h_j\ge\frac12 L_j^{-1}\log(\delta_{j-1}/\delta_j)$. Given $m$, take $N$ so the finite estimate's duration condition holds. Start with $a_N$ at zero and follow $a_N,a_{N-1},\ldots,a_m$ in this order, each for $h_j$ or until $T$.

At entry to $a_N$, $d_{a_N}(0)\le(1+4/3)\delta_N\le4\delta_N$. Suppose the entry bound at $j$ is $4\delta_j$. The integrated residual plus viscosity cost on the piece is at most $2\delta_j$. Thus everywhere on the piece
$$
 d_{a_j}\le \frac{\delta_{j-1}}{2\delta_j}\,(4\delta_j+2\delta_j)
 =3\delta_{j-1}.
$$
By (3) the next entry costs at most $4\delta_{j-1}$. Adding $\|v-a_j\|\le(4/3)\delta_j$ gives the advertised bound throughout. This proves the finite estimate.

For each fixed $m$ the required $N$ is finite before viscosity or initial error is sent to zero. Then let $m$ tend to infinity. The energy inequality at $T$ and conservation for $v$ give vanishing dissipation. With zero viscosity and exact initial data the same finite argument works for every $m$, proving admissible Euler uniqueness.

## 4. What is gained

The criterion allows *all* the individual useful times $h_j$ to shrink to zero. The point is to add them in decreasing index order. It does not assert that positive-viscosity Leray–Hopf solutions are unique. Unlike the selection phenomenon in [Bardos, Titi and Wiedemann](https://arxiv.org/abs/1208.2352), the class here already has uniqueness under the Euler energy inequality. It addresses roughness in three dimensions, not selection between several admissible Euler continuations. No assertion for arbitrary finite-energy data follows.

The relative-energy estimate is classical. The change of scales builds on our earlier work on predicting Reynolds stresses from initial data in [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714) and on a local filtered-strain calculation. The proposed contributions are the summable-error, divergent-time criterion with a finite viscosity tolerance and its strict separation example. See [the guide](README.md) for the distinction from earlier constructions.

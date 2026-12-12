# Energy crossing a growing wave-number cutoff

Working proof for PC‑714 · 12 December 2026 · Denis Titov (DTitovAI), Independent researcher · Developed with OpenAI Codex · Local research draft

## 1. Statement

In the [same experiment](upper.md) let $\phi$ be a fixed smooth real radial multiplier between zero and one, equal to one on $|\xi|\le1$ and zero for $|\xi|\ge5/4$. Write $H_q=\phi(D_x/q)$ for the Fourier multiplier with symbol $\phi(k/q)$ and $G_q$ for its convolution kernel, where $q\ge1$ is an **integer**. The extra condition on the transition is chosen to isolate the unit shell after rescaling in the lower bounds. Take
$$
 E_q(u)=\tfrac12\langle u,H_q u\rangle,\qquad
 J_q(u)=\langle\nabla H_q u,u\otimes u\rangle,\qquad
 I_q(t)=\int_0^t J_q(u(s))\,ds .
$$
Thus $-J_q$ is outward flux for this smooth spectral cutoff, with the usual viscous dissipation kept separate. We include mean energy, which is constant. The upper bounds also work for a fixed smooth annulus scaled by $q$. A sharp moving cutoff has a different kernel and is not included.

Let $K=t^{-1/(1-h)}$, $0<\nu\le t^{(1+h)/(1-h)}$, and restrict
$$
 1\le q\le K^{h/(3/2+h)}.
 \tag{14}
$$
The box is fixed. Define the eddy-scale time variable $\theta=q^{1-h}t$ and $K_\theta=K/q$. For each fixed observation order at least two, the minimax errors for $J_q$ have the following sizes up to positive constants independent of $q,t,\nu$ in this regime:
$$
 \begin{array}{ll}
 2:& q^{1-3h},\\
 3:& q^{1-3h}\theta L_h(K_\theta),\\
 m\ge4:& q^{1-3h} K_\theta^{-2h}=q^{1-h}K^{-2h}.
 \end{array}
 \tag{15}
$$
Multiply by $t$ for $I_q$ and $E_q$. For exact observations through three and a fourth tensor at uniform error $\epsilon\in[0,1]$, the risk for $J_q$ is comparable to
$$
 q^{1-3h}\mathcal B_h(\theta,\min(1,q^{4h}\epsilon))
 \tag{16}
$$
with [the function in (12)](noise.md), again with an extra $t$ for $I_q$ and $E_q$. In particular at $h=1/3$ and $q\le t^{-3/11}$, the exact order-four error for $J_q$ scales as $t q^{2/3}$. The threshold for retaining that rate is $\epsilon=O(t^{3/2}q^{-1/3})$. These are asymptotic orders in fixed units. Nothing here requires an inertial range or a nonzero mean cascade in every flow.

## 2. Cancellation and comparison

Use the smooth Euler reference $v$ at resolution $N\asymp K$ from §2 of the upper proof and write $w=u-v$. All implicit constants can depend on $\phi$ as well as $h$. For a velocity $f$ set $\delta f=f(x+z)-f(x)$. For smooth solenoidal fields,
$$
 J_q(f)=-\tfrac14\iint \nabla G_q(z)\cdot\delta f\,|\delta f|^2\,dz\,dx .
 \tag{17}
$$
Integrals on the torus use probability volume, including in the kernel normalization. Expand the product. Single-position terms integrate to zero in $z$, the two terms coupling one velocity to the speed squared at the opposite point vanish by solenoidality, and the two remaining terms coincide by exchanging points and using the odd derivative. This gives (17). We only use (17) directly for smooth fields.

For a smooth $v$ define the vector $F_q(v)$ by varying the right hand side, with no projection:
$$
 F_q(v)(x)=\tfrac12\int\left(\nabla G_q|\delta v|^2+
             2(\nabla G_q\cdot\delta v)\delta v\right) dz .
$$
Its pairing with a solenoidal test is the first variation of $J_q$. Exchanging points as above explains the factor $1/2$. Derivatives of $G_q$ of order $j$ have absolute $\rho$-moment at most $C q^{j-\rho}$. In particular $|J_q(v)|\lesssim q^{1-3h}$ and $\|F_q\|_\infty\lesssim q^{1-2h}$.

We give details of the comparison because a straightforward estimate involving an unbounded third moment of the actual solution would not suffice. With $D=\partial_s+v\cdot\nabla$ one has
$$
 \begin{split}
 [F_q]_h&\lesssim q^{1-h},\\
 \|\nabla^j F_q\|_\infty&\lesssim q^{1-h}N^{j-h}\quad(j=1,2),\qquad
 [\nabla^2F_q]_{\alpha}\lesssim q^{1-h}N^{2+\alpha-h},\\
 \|D F_q\|_\infty&\lesssim q^{1-h}N^{1-2h}.
 \end{split}\tag{18}
$$
In the spatial estimates a factor without derivatives costs $|z|^h$. When two differentiated factors occur use (1) twice and $q\le N$. For the last Hölder estimate one can use $[\delta v]_\alpha\lesssim N^{\alpha-h}$ by interpolation, where $\alpha=1/2>h$. In the material derivative transport the integration point $x+z$ by its own velocity, which preserves volume. The kernel derivative then gains a factor $\delta v$ and the remaining differentiated increments cost $2\|Dv\|_\infty$. This gives $O(q^{2-3h}+q^{1-h}N^{1-2h})$, as required.

Consequently $V=q^{h-1}F_q(v)$ obeys exactly the spatial block bounds and material derivative estimate required in §3 of the upper proof. The projected-test argument there gives
$$
 |\langle F_q(v),w\rangle|\lesssim q^{1-h} N^{-2h}.
$$
For the terms quadratic in $w$ the mixed version of (17) costs $O(q^{1-h}\|w\|_2^2)$ by the two $L^2$ factors and the increment of $v$. Approximation by smooth solenoidal $w$ is valid since $H_q$ has finite rank at each fixed $q$ and the mixed integral is continuous on $L^2$. For the purely cubic term use the original formula, not the integral of absolute cubes:
$$
 |J_q(w)|\le \|\nabla H_q w\|_\infty\|w\|_2^2
      \lesssim q^{5/2}N^{-3h}\lesssim q^{1-h}N^{-2h}.
$$
The last inequality is precisely where (14) is used. Thus the comparison error for $J_q$ is $O(q^{1-h}N^{-2h})$, with no assumed future $L^\infty$ bound on $u$.

## 3. Two derivatives of the flux and the rule

Transport both points of (17) with $v$. Since $Dv=-\nabla p$,
$$
 \tfrac d{ds} J_q(v)=-\langle F_q(v),\nabla p\rangle
 -\tfrac14\iint \delta v^\top(\nabla^2 G_q)\delta v\,|\delta v|^2 .
 \tag{19}
$$
Here $F_q$ must be the unprojected expression in §2 because $Dv$ is not solenoidal. The second term is $O(q^{2-4h})$. In the first term sum the pressure blocks below $q$ against $\|F_q\|_\infty$ at cost $O(q^{2-4h})$. From $q$ to $N$, a block at $l$ costs $O(l^{1-2h}q^{1-h}l^{-h})$ by (18) and frequency matching. The tail above $N$ costs at most $C q^{1-h}N^{1-3h}$ using (2). Thus
$$
 |J_q'(v)|\lesssim q^{2-4h}L_h(K/q).
$$
For a second derivative the terms differentiating the double integral in (19) cost at most $C(q^{3-5h}+q^{2-3h}N^{1-2h})$ by the same transport. Pairing $D F_q$ against $\nabla p$ costs $O(q^{1-h}N^{2-4h})$. Pairing $F_q$ against $D\nabla p$ costs the same by (18) and the proof of (5) for the normalized test $q^{h-1}F_q$. That argument for $D\nabla p$ used only spatial block bounds of the test. Since $q\le N$, the second derivative therefore costs $O(q^{1-h}N^{2-4h})$.

At order four use $J_q(a)+s A_{q,N}(a)$ with $A_{q,N}$ the Euler derivative (19) at $S_N a$. The comparison and Taylor argument now gives $O(q^{1-h}K^{-2h})$ error throughout the forecast interval. At order three discard the derivative, at order two discard both terms. This gives (15) for $J_q$. Integrate for $I_q$. For final energy add the known initial energy to the predicted integral. Indeed the instantaneous viscous subtraction has size
$$
 \nu\|\nabla H_q^{1/2} u\|_2^2
 \lesssim \nu(q^{2-2h}+q^2 N^{-2h})\lesssim q^{1-h}K^{-2h},
$$
using (1) on the blocks of $v$, the comparison bound for $w$, and $\nu\lesssim K^{-1-h}$. Its integrated effect fits the same error budget. The square root is used only in the $L^2$ multiplier norm.

## 4. Noise and sharpness

For $q\le M\le N$ dyadic the analogue of (13) is
$$
 \begin{split}
 |A_{q,N}-A_{q,M}| &\lesssim q^{1-h}\left(M^{1-3h}+\sum_{M<l\le N}l^{1-3h}\right),\\
 |\widehat{\mathbb E A_{q,M}}-\mathbb E A_{q,M}| &\lesssim q M\epsilon.
 \end{split}
$$
For the quartic double integral one changed increment costs $O(M^{-h})$ in supremum, hence the integral changes by $O(q^{2-3h}M^{-h})$, within this bound since $q\le M$ and $1-2h>0$. In the pressure pairing the change of $F_q$ is bounded by $C q^{1-h} M^{-h}$. Pair it against the gradient of the pressure of the coarser start, of size $O(M^{1-2h})$. For the difference of pressures use the low-block difference estimate in §2 of the noise proof and match the block of $F_q$ at $l$ at cost $C q^{1-h}l^{-h}$. Above $M$ sum absolute estimates as in §3. The noise cost follows by expanding (19), using kernel norms $O(q^2)$ and $O(q M)$ respectively for the quartic and pressure terms.

When $q^{4h}\epsilon$ is small choose a dyadic cutoff comparable to
$\min(N,(\epsilon q^h)^{-1/(3h)})$
with $M\ge q$. At exact data use $N$. If the noise is comparable to or above $q^{-4h}$ use the order-three rule. Substitution into the preceding bounds and the geometric sums gives (16). For example, rescale $M$ by $q$ to obtain the same calculation as (13) with $\epsilon$ replaced by $q^{4h}\epsilon$ and $K$ replaced by $K/q$. Rounding near either endpoint costs a fixed factor.

For matching lower bounds use the smooth zero-mean fields from the [examples](lower.md) and [noise proof](noise.md) at time $\theta$, viscosity $\nu'=q^{1+h}\nu\le\theta^{(1+h)/(1-h)}$. From a path $u'$ form the solution
$$
 u(s,x)=q^{-h}u'(q^{1-h}s,qx).
$$
Here $q$ is integral, so this is a periodic evolution at viscosity $\nu$, preserving homogeneity and the initial class bound. On this sublattice the only nonconstant frequencies seen by $H_q$ are the rescaled unit frequencies, with multiplier one. Thus the three targets scale from the unit-shell ones by $q^{1-3h}$ for $J$ and $q^{-2h}$ for $I,E$. Exact moment matches persist. Fourth-order differences are multiplied by $q^{-4h}$, so the noise pairs at error $\min(1,q^{4h}\epsilon)$ are valid after rescaling. This proves the lower bounds.

## 5. Boundary of the result

The cutoff interval (14) is sufficient. Its endpoint is not proved necessary. For $h=1/3$ the largest power captured is $t^{-3/11}$ whereas $K=t^{-3/2}$ is much larger. For fixed small $t$ this result alone does not move the cutoff arbitrarily far by just lowering $\nu$. It does not prove that an inertial range occurs or persistently transports energy. The limitation is the cubic term in the difference field $w$, known at later times only in energy. Improving the bound on its effective concentration or showing an obstruction there would address a specific missing step.


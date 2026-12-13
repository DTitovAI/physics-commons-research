# Material coordinates and smooth continuation

This common appendix covers the two periodic problems [PC-723](https://openrsi.foundation/openrsi-physics/#commons/p/PC-723) and [PC-956](https://openrsi.foundation/openrsi-physics/#commons/p/PC-956). Each proof uses only the relevant cases. All integrals use unit volume on the unit two-torus. Write $(\nabla v)_{ij}=\partial_j v_i$ and take the divergence of a matrix row by row.

## Equations

Write $E=C-I$, set $D_t=\partial_t+u\cdot\nabla$, and use
$$
 m D_t u-\Delta u+\nabla p=q\,\operatorname{div} E,\qquad
 \operatorname{div}u=0,\qquad
 D_t C=(\nabla u)C+C(\nabla u)^T-r(C-I).                       \tag{A1}
$$
For the Stokes problem use $m=0$, $q=r=1$. In the inertial problem $m=\mathrm{Re}/(1-\alpha)$, $r=1/\mathrm{We}$, $q=\alpha/((1-\alpha)\mathrm{We})$ and pressure is divided by $1-\alpha$. These follow by substituting $\tau=\alpha E/\mathrm{We}$. Velocity and pressure have zero mean. In the inertial case one may subtract the conserved mean velocity by a Galilean change of frame.

For a volume-preserving particle map $X(a,t)$, put $F=\nabla_a X$, $D=F-I$, $B=F^{-1}$, $U=u\circ X$, $H=\nabla_a U$, $G=(\nabla u)\circ X=HB$. Thus $F_t=H$, $B_t=-BG$, $\operatorname{tr}G=0$. The initial map may be a volume-preserving relabeling. Pullback preserves means. Since $B^T=\operatorname{cof}F$ has divergence-free rows by equality of mixed partials,
$$
 (\operatorname{div} S)\circ X=\operatorname{div}_a((S\circ X)B^T).
$$
Consequently, for $P=p\circ X$, $E_L=E\circ X$,
$$
 mU_t=\operatorname{div}_a[HBB^T-PB^T+q E_L B^T].              \tag{A2}
$$
The exact solution along paths is
$$
 C\circ X(t)=e^{-rt}F(t)B(0)(C_0\circ X(0))B(0)^TF(t)^T
  +r\int_0^t e^{-r(t-s)} F(t)B(s)B(s)^TF(t)^T\,ds .             \tag{A3}
$$
This is obtained by differentiating $B(C\circ X)B^T$. It preserves strict positivity at every finite smooth time.

## Norm and projections

Use the Wiener norm $\|f\|=\sum_{k\in 2\pi\mathbb Z^2}|\widehat f(k)|$ with Euclidean or Frobenius lengths, including the constant coefficient. Numerical factors from finite-dimensional linear maps are absorbed in constants. Matrix multiplication obeys the algebra inequality by convolution. For a mean-zero vector put $\|v\|_{-1}=\sum_{k\ne0}|\widehat v(k)|/|k|$. We have $\|v\|^2\le\|v\|_{-1}\|\nabla v\|$ by Cauchy–Schwarz.

Let $\Pi$ denote the orthogonal projection onto gradients of divergence-free periodic vector fields. At nonzero frequency let $n=k/|k|$ and $P_n=I-nn^T$. Then $\Pi S$ has coefficient $(P_n\widehat S n)\otimes n$. The zero coefficient is zero. This is also a contraction in the Wiener norm. Every mean-zero row gradient $J$ satisfies
$$
 \|J-\Pi J\|=\|\operatorname{tr} J\|.
$$
In particular, $\|H-\Pi H\|\le C\|D\|\|H\|$ for $\|D\|$ small. A mean-zero gradient is uniquely specified by its projection and its trace, with bounded inverse given by the above Fourier formula. The divergence of $S-\Pi S$ is a gradient.

## Local solutions and continuation

Here is the precise smooth continuation argument used in both proofs. Smooth periodic data have a unique local smooth solution. It continues past any finite time $T$ if
$$
 \sup_{t<T}\|E(t)\|_{L^\infty}+\int_0^T\|\nabla u(t)\|_{L^\infty}\,dt<\infty.       \tag{A4}
$$
In this statement positive definiteness is preserved by (A3).

For details, take integer $s\ge4$. Write $Y=\|E\|_{H^s}$, $V=\|u\|_{H^s}$ and $Z=\|\nabla u\|_{H^s}$. Commuting spatial derivatives in the stress equation, using incompressibility to drop the undifferentiated transport, gives
$$
 \tfrac12 (Y^2)'\le c_s\|\nabla u\|_\infty Y^2+c_s(1+\|E\|_\infty)ZY.
$$
For derivative order $j\ge1$ every mixed term is bounded using the $L^2$ product of derivatives of $\nabla u$ and $E$ of orders $l$ and $j-l$. The periodic Gagliardo–Nirenberg inequality between $L^\infty$ and $H^j$ with exponents $2j/l$ and $2j/(j-l)$, then weighted arithmetic-geometric mean, gives the two displayed terms. Order zero is immediate. For $m=0$, $Z\le qY$ by the Fourier formula. For fixed $m>0$, the velocity estimate is
$$
 (m/2)(V^2)' +Z^2\le c_s m\|\nabla u\|_\infty V^2+qYZ.
$$
The velocity commutator for order $j\ge2$ uses the same interpolation between $\|\nabla u\|_\infty$ and $\|\nabla u\|_{H^{j-1}}$ on both factors. Young's inequality absorbs half the viscous term in the sum of the two estimates. Thus on (A4) every Sobolev norm stays finite by Gronwall. No continuation constant uniform in $m>0$ is required.

For local construction take Fourier projections onto the first finitely many frequencies, applying the divergence-free projection to the momentum equation. For $m=0$ solve for velocity by the exact Stokes multiplier at each step. The displayed estimates persist because the cutoffs are orthogonal and commute with derivatives. At $s=4$ Sobolev embedding closes a polynomial differential inequality and supplies a common local time. Higher $s$ then obey the linear bounds above. Time derivatives are bounded locally in $H^{s-2}$ by (A1) and the projections. Compact Sobolev inclusion and interpolation give strong convergence along a diagonal subsequence on this interval in every fixed spatial Sobolev order, using higher bounds as needed. The limit satisfies (A1). For uniqueness subtract two smooth solutions and test the differences in $L^2$. The transport error is bounded by the velocity difference times the bounded stress gradient of the second solution. Stretching errors involve at most the gradient of the velocity difference times a bounded tensor. The Stokes estimate or viscous absorption and Gronwall give uniqueness. These constructions and (A4) suffice throughout. In particular the Wiener estimates below are a priori estimates on smooth time intervals and do not rely on an endpoint existence theorem.

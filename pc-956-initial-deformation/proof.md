# Nondiffusive Oldroyd-B with large hidden stress and an initial deformation at vanishing inertia

Denis Titov · Independent researcher · [PC-956](https://openrsi.foundation/openrsi-physics/#commons/p/PC-956)

## 1. Statement

Consider the periodic problem in [material coordinates, (A1)](coordinates.md). Set
$$
 m=\frac{\mathrm{Re}}{1-\alpha},\qquad
 r=\frac1{\mathrm{We}},\qquad q=\frac{\alpha}{(1-\alpha)\mathrm{We}} .
$$
The constants $q,r>0$ are fixed. Use smooth initial data on the unit two-torus, $C_0=I+E_0$ positive definite and symmetric, $u_0$ divergence-free of zero mean. The norm $\|\cdot\|$ is the sum of Euclidean or Frobenius lengths of Fourier coefficients, $\|\cdot\|_{-1}$ weights nonzero frequencies by the inverse wave number. For a nonzero wave vector with unit direction $n$, $\Pi$ extracts $((I-nn^T)\widehat E n)\otimes n$, capturing the part of stress that forces solenoidal velocity. It kills the mean. Put
$$
 M=\|E_0\|,\qquad b=\|\Pi E_0\|,\qquad d_0=m\|u_0\|_{-1}+b .
$$

**Theorem 1.** There are $c,C>0$ depending only on $q,r$ such that
$$
 d_0\le c\exp(-C M)                                               \tag{1}
$$
gives a unique global smooth solution with positive definite conformation, for every $m>0$. In particle labels starting at the identity, the bound is
$$
 m\sup_{t\ge0}\|U(t)\|_{-1}+\int_0^\infty\|\nabla_a U\|\,dt
 \le C e^{C M}d_0.                                                \tag{2}
$$
The same result holds at $m=0$ with no velocity datum and zero velocity contribution to $d_0$. These are initial-data conditions. Large $M$ requires a correspondingly small projected stress and scaled velocity. There is no smallness condition on stress derivatives or total initial kinetic energy.

**Theorem 2.** Let $u_0=w/m$ with $\|w\|_{-1}+b\le c\exp(-C M)$, reducing $c$ and increasing $C$ if necessary. First run unforced incompressible Navier–Stokes with unit viscosity from $w$ in time $\sigma$. Denote its particle map by $Y$, material velocity by $V$, gradient $\nabla_a Y$ by $F_f$, and limiting map and gradient by $Y_\infty,F_\infty$. Start the zero-inertia Oldroyd-B evolution from
$$
 C_{\rm eff}(Y_\infty(a))=F_\infty(a) C_0(a)F_\infty(a)^T .          \tag{3}
$$
Use $Y_\infty$ as the initial labeling of that slow evolution, with gradient $F_s$ and material velocity $U_s$. Both auxiliary evolutions are global and smooth. For the original solution let $F_m$ be the particle gradient and $U_m$ its material velocity. Define
$$
 F_a(t)=F_f(t/m)+F_s(t)-F_\infty,\qquad
 U_a(t)=m^{-1}V(t/m)+U_s(t).
$$
Use $\Sigma$ as defined in (5) below. Put $\Sigma_f=F_f F_f^T-I$, $\Sigma_\infty=F_\infty F_\infty^T-I$ and $\Sigma_a(t)=\Sigma_f(t/m)+\Sigma_s(t)-\Sigma_\infty$. Then for all sufficiently small $m>0$,
$$
 \begin{split}
 &\sup_{t\ge0}\big(\|F_m-F_a\|+\|\Sigma_m-\Sigma_a\|+
                   m\|U_m-U_a\|_{-1}\big)
 +\int_0^\infty \|\nabla_a(U_m-U_a)\|\,dt \le C_M m .             \tag{4}
 \end{split}
$$
The constants and the upper cutoff on $m$ can depend on $M,q,r$. They do not depend on higher derivatives of $w,E_0$. The same $O_M(m)$ accuracy uniformly in time holds in the Wiener algebra for material conformation using (5) with $F_a,\Sigma_a$. In particular after any fixed positive time the material deformation and conformation converge uniformly to the slow ones. There is no uniform-in-time unweighted velocity assertion.

The [proof of Theorem 2 and shear example](layer.md) shows that dropping the fast deformation can cause an order-one error even for $C_0=I$. **Theorem 3.** The [joint large-load estimate](loads.md) also allows **arbitrarily large projected input** on a different class. For a fixed stable pressure-balanced profile $A$ with gap as specified there, set $E_0=K(A_N+R)$ with $A_N(a)=A(Na)$. It suffices that $\|R\|+\|w\|_{-1}$ and $m(1+K)$ are both sufficiently small, with no frequency restriction. In this case the error in (4) is at most $C m(1+K)(\|w\|_{-1}+\|\Pi R\|)$ uniformly in $K,N$. The same estimate includes the material conformation error divided by $1+K$. Its load dependence is sharp for this approximation. This argument uses the [stiffness appendix](stiffness.md) and the fast estimate from the initial-layer proof, independently of (1).

These are partial results. The general large-data problem and the full plane remain outside their scope.

## 2. Material equations without a derivative on the pressure

Use $D=F-I$, $H=\nabla_a U$, $G=HB$, $B=F^{-1}$ as in the [common appendix](coordinates.md). Smallness of $\|D\|$ is used on a bootstrap interval. Write
$$
 C\circ X=I+\Sigma+e^{-rt}F E_0 F^T,\quad
 \partial_t\Sigma+r\Sigma=H+H^T+\mathcal N,\qquad
 \mathcal N=G+G^T-H-H^T+G\Sigma+\Sigma G^T.                       \tag{5}
$$
For the original problem $D(0)=\Sigma(0)=0$. We also allow a small volume-preserving initial deformation and a small $\Sigma(0)$, always keeping the same label field $E_0$ in (5). Formula (5) follows by differentiating the inherited term. It is important that the large $E_0$ does not multiply $H$ in the $\Sigma$ equation.

The Eulerian pressure is the scalar double Riesz operator with symbol $n^T\widehat S n$ on $S=qE-mu\otimes u$, zero at frequency zero. This follows by taking the divergence of (A1). Its expression in labels will be written $\mathcal R_D$. It is bounded on the Wiener algebra and locally Lipschitz in $D$ for small $\|D\|$, in operator norm. Here is a construction that also supplies an extension to small arbitrary matrices $D$ for use in (4). Use $B=(I+D)^{-1}$. For each column $W$ of a tensor in labels, solve
$$
 \operatorname{div}_a(BB^T\nabla_a f)=\operatorname{div}_a(BW).
$$
At zero this maps $W$ to $\nabla f$ by the longitudinal Fourier projection. For small $\|D\|$, move $BB^T-I$ to the right and use the Neumann series in the space of gradients, since the Wiener norm is an algebra norm. The solution and its first derivative in $D$ are bounded by constants times $\|W\|$. Take the corresponding diagonal component of $B^T\nabla f$ for each column and sum. For physical $D$, the divergence identity in (A2) shows that this gives exactly the pulled-back pressure operator, with mean zero. This provides the asserted bounded extension with no need to estimate composition by a diffeomorphism on the Wiener algebra.

Define linear operators in the tensor argument
$$
 L_D(S)=(S-(\mathcal R_D S)I)B^T,\quad
 V_D(H)=H(BB^T-I),\quad
 J_D(S)=(\mathcal R_D S)B^T .
$$
The operators and their first derivatives in $D$ have uniformly bounded norms in a fixed small ball. Also $\|V_D\|+\|L_D-L_0\|\le C\|D\|$. For the flat operator $\operatorname{div}L_0(S)=\operatorname{div}\Pi S$ and $L_0(I)=I$. We obtain
$$
 \begin{split}
 D_t^{\rm lab}&=H,\\
 m\partial_t U-\Delta_a U&=q\operatorname{div}_a L_0(\Sigma)
                                     +\operatorname{div}_a\mathcal B,\\
 \mathcal B&= V_D(H)+q(L_D-L_0)\Sigma
              +q e^{-rt}\mathcal L(D)+m J_D(U\otimes U),\\
 \mathcal L(D)&=\Pi E_0+L_D(F E_0 F^T)-L_0(E_0).
 \end{split}                                                     \tag{6}
$$
Here $D_t^{\rm lab}$ means the ordinary derivative of $D$ at fixed label. We have removed a flux of zero divergence. In particular $\|\mathcal L(0)\|=b$ and $\mathcal L$ has Lipschitz constant at most $C M$ in that ball. Only the momentum pressure produces a quadratic velocity term.

## 3. A uniform linear estimate

For the system
$$
 mU_t-\Delta U=q\operatorname{div} L_0(\Sigma)+\operatorname{div}P,
 \qquad \partial_t\Sigma+r\Sigma=H+H^T+Q
$$
define for a time interval $[0,t]$
$$
 \mathcal X(t)=m\sup_{s\le t}\|U(s)\|_{-1}+\int_0^t\|H\|,\qquad
 \mathcal Y(t)=\sup_{s\le t}\|\Sigma(s)\|+\int_0^t\|\Sigma\|.
$$
All time integrals use Lebesgue measure. For zero-mean $U$, regardless of its divergence in labels,
$$
 \mathcal X(t)+\mathcal Y(t)\le
 C_{q,r}\left[m\|U(0)\|_{-1}+\|\Sigma(0)\|+
               \int_0^t(\|P\|+\|Q\|)\right].                    \tag{7}
$$
This estimate also holds for $m=0$, without prescribing $U(0)$.

To prove it take any nonzero mode with $n=k/|k|$. For $m>0$ write $a=|k|^2/m$, $z=i|k|P_n\widehat U$, $v=P_n\widehat\Sigma n$. The projected equations are
$$
 z'=-az-aqv-aP_n\widehat P n,\qquad
 v'=z-rv+P_n\widehat Q n .
$$
The longitudinal component obeys the scalar heat equation with flux input, as the $L_0$ term is transverse. For the transverse block let $(z,v)$ now denote the homogeneous scalar response starting at $(a,0)$. Then
$$
 v''+(a+r)v'+a(r+q)v=0,\qquad v(0)=0,\quad v'(0)=a .
$$
For two real decay rates the solution is $a$ times the convolution of their decaying exponentials, including the repeated-root case. Its integral norm is $1/(r+q)$. For complex rates $v=a e^{-(a+r)t/2}\sin(\omega t)/\omega$, so $\int_0^\infty |v|\le4a/(a+r)^2\le1/r$. For both regimes the first equation gives $\int |z|\le1+q/r$. Moreover $(z^2+aqv^2)'=-2az^2-2aqrv^2$, so $\sup |z|/a\le1$.

An initial $v_0$ and forcing $\widehat Q$ can first be split off as the solution of the scalar damped equation without the $z$ term, and then fed back as external flux of integral norm at most $(q/r)(|v_0|+\int|\widehat Q|)$. Apply Duhamel with the preceding response. The scale $|z|/a$ is exactly $m|P_n\widehat U|/|k|$. Sum over modes, using the scalar heat bound for the longitudinal part. All components of $\Sigma$, including its mean, are now estimated by integration of its damped equation. For $m=0$ one has $z=-qv-P_n\widehat P n$, hence the transverse decay rate is $r+q$ and the longitudinal gradient is controlled directly by $P$. This proves (7).

## 4. Uniform control and comparison

Write $Z(t)=\mathcal X(t)+\mathcal Y(t)$, $d=\|D(0)\|$. We allow additional flux $P_*$ on the right in (6), under the divergence, and additional source $Q_*$ in (5). We will use these also for an approximate evolution that need only satisfy the displayed extended system and have mean-zero velocity. Define
$$
 \eta_t=m\|U(0)\|_{-1}+\|\Sigma(0)\|+d+\frac qr b
                  +\int_0^t(\|P_*\|+\|Q_*\|).
$$
While $d+Z(t)$ is small, $\sup_{s\le t}\|D(s)\|\le d+\mathcal X(t)$. From (5)–(6) one gets
$$
 \begin{split}
 \|\mathcal N\|&\le C(\|D\|+\|\Sigma\|)\|H\|,\\
 \|\mathcal B\|&\le C\|D\|(\|H\|+q\|\Sigma\|)+q e^{-rt}(b+C M\|D\|)
                 +Cm\|U\|^2 .
 \end{split}
$$
The last term has time integral bounded by $C\mathcal X^2$ by the interpolation in the common appendix. Thus (7) gives
$$
 d+Z(t)\le C_1\eta_t+C_1(d+Z(t))^2+
          C_1 M\int_0^t e^{-rs}(d+Z(s))\,ds .                  \tag{8}
$$
With $d+Z$ below a sufficiently small fixed cutoff, absorb the quadratic term and apply Gronwall. This bounds $d+Z(t)$ by $2 C_1 \eta_t\exp(2C_1 M/r)$. If $\eta_t$ is small enough in the form (1), the bound is strictly below half the cutoff. Start the bootstrap at time zero and use continuity. For exact data with $m=0$ there is no velocity initial term. For all physical solutions, (5) bounds the supremum of the physical conformation and $\int\|G\|$ controls the integral of the velocity Lipschitz norm. The continuation argument (A4) proves Theorem 1, as well as the variant with a small initial relabeling and small $\Sigma(0)$ used in Theorem 2. The constants can force the bootstrap size to be as small as needed by reducing the prefactor in (1).

Here is a stability form used in [the initial-layer proof](layer.md). Compare two solutions of (5)–(6) with identical $m,q,r,E_0$, allowing residuals. Suppose both have $d+Z(\infty)\le\delta$ with $\delta$ sufficiently small depending on $q,r$. Put $\Delta$ in front of a variable for its difference. Let $W(t)$ denote $\|\Delta D(0)\|$ plus the norms $\mathcal X,\mathcal Y$ evaluated on differences. Then
$$
 W(t)\le C e^{C M}\left[\|\Delta D(0)\|+m\|\Delta U(0)\|_{-1}
 +\|\Delta\Sigma(0)\|+\int_0^t(\|\Delta P_*\|+\|\Delta Q_*\|)\right].     \tag{9}
$$
Indeed, by the product rule for differences, the integrated difference of every nonlinear term except $q e^{-rt}\mathcal L(D)$ costs at most $C\delta W(t)$. For the velocity products use
$$
 m\int_0^t\|\Delta U\|\,\|U_i\|
 \le \left(m\int_0^t\|\Delta U\|^2\right)^{1/2}
     \left(m\int_0^t\|U_i\|^2\right)^{1/2}\le W(t)\mathcal X_i(t).
$$
The difference in the operator $J_D$ costs at most $C W(t)\mathcal X_i(t)^2$. The inherited stress contributes at most $C M\int_0^t e^{-rs} W(s)\,ds$. Apply (7), absorb and use Gronwall. This argument works entirely in fixed labels. In particular it needs no composition bound for the Wiener norm and no time-uniform control of the unscaled initial velocity.

## 5. Size of the class

For instance take $E_0=M_1 f I+R$ with $M_1>0$, smooth positive nonconstant $f$ and smooth symmetric $R$ of sufficiently small norm. The first part is invisible to the flat projection even if its frequencies and amplitude are large. One can also add a large positive divergence-free matrix field. With $M$ fixed, the smallness required of $\Pi R$ does not involve derivatives. For any fixed $m>0$, the two perpendicular shear velocities
$$
 u_0=\frac{\delta}{m}
 (2\pi N\cos(2\pi N x_2),\,2\pi L\sin(2\pi L x_1))
$$
have $m\|u_0\|_{-1}=2\delta$ independently of $N,L$. Choose $N\ne L$ and $\delta$ small in (1). Both velocity components can simultaneously have arbitrarily large kinetic energy. This is an open smallness condition for the projected combination at each such smooth datum with strict margin. It does not bound general large low-frequency velocities.

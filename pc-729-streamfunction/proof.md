# Sharp logarithmic loss for steady planar heat transport

Denis Titov · Independent researcher · 14 December 2026

[Physics Commons PC-729](https://openrsi.foundation/openrsi-physics/#commons/p/PC-729) · [AIM problem 160](https://github.com/MColbrook/AIM/blob/main/problems/160-two-dimensional-wall-transport.md)

**Proposed full written solution.** Independent mathematical and priority review requested.

## 1. Result

Work in the horizontally periodic strip of height one. Write $x$ for the horizontal coordinate and $y$ for height. Integrals and norms use horizontal averages, so the integral of one is one. The period may be any fixed positive number. Take a smooth steady planar field $u=(v,w)$ with $\nabla\cdot u=0$ and $u=0$ at the walls. Write $P=\mathrm{Pe}$ and suppose $\|\nabla u\|_2\le P$. Let
$$
 u\cdot\nabla T=\Delta T,\qquad T(x,0)=1,\qquad T(x,1)=0,\qquad
 J=\int|\nabla T|^2 .
$$

**Theorem.** For $L=\frac23\log P\ge 1$,
$$
 J\le 49\,P^{2/3}L^{-4/3}.                                           \tag{1}
$$
Here $\log$ denotes the natural logarithm. We do not optimize the numerical constant.

In particular the limit of $M_2(P)/P^{2/3}$ is zero. The answer to the positive-liminf question is **no**. Combined with the known planar steady construction, this gives
$$
 M_2(P)\asymp P^{2/3}(\log P)^{-4/3}.
$$

The new step proposed here is the upper bound. [Doering and Tobasco, Theorem 1.2 and §§3, 5](https://arxiv.org/pdf/1712.08945) give the lower construction and the upper bound without this logarithmic gain. Their general supremum also allows time dependence. It is the **specific construction** in §5, especially §5.4, that supplies the steady planar lower bound. [Kumar, equations (1.4)–(1.6) and Conjectures 1.3 and 1.4 on p. 9](https://arxiv.org/pdf/2205.03367#page=9) uses power budget $P_{\rm K}=P^2$. Thus (1) gives the little-o in Conjecture 1.3 and matches the order in Conjecture 1.4, up to multiplicative constants. Kumar's three-dimensional result allows transport of order $P^{2/3}$.

[Souza, Tobasco and Doering, p. A34-24, question (ii)](https://sandreza.github.io/files/wall-to-wall-optimal-transport-in-two-dimensions.pdf#page=24) explicitly ask about this logarithmic upper order. We address the asymptotic part for steady no-slip fields. We make no assertion about the moderate-budget question there.

The mechanism is a single test of the conserved heat current. It has logarithmically separated boundary values. Its advective derivative is an exact horizontal derivative of a function of height and streamfunction, bounded at each fixed choice of the parameters. The cost of its other derivatives is controlled by integrating a primitive of the same weight.

## 2. Streamfunction and the conserved current

Use the periodic streamfunction
$$
 \psi(x,y)=-\int_0^y v(x,z)\,dz,\qquad u=(-\psi_y,\psi_x).
$$
Indeed $\psi_x=w(x,y)-w(x,0)=w(x,y)$. Its bottom trace is zero. Its top trace can be a different constant, so this argument permits horizontal throughflow. Its gradient vanishes on both walls. We have
$$
 \|\Delta\psi\|_2=\|D^2\psi\|_2=\|\nabla u\|_2\le P,\qquad
 \|\psi_y/y\|_2\le2\|\psi_{yy}\|_2\le 2P.                             \tag{2}
$$
For the first equality, two integrations by parts give $\int\psi_{xx}\psi_{yy}=\int\psi_{xy}^2$. Periodicity and $\psi_x=0$ at the walls remove the boundary terms. For the second inequality, integrate $f^2/y^2$ by parts from zero to one for $f=\psi_y$ with $f(0)=0$. The top term is $-f(1)^2$ and the remaining integral is $2\int ff'/y$. Apply Cauchy–Schwarz.

The current $j=uT-\nabla T$ is divergence free. Its mean vertical component is independent of height and equals $J$. Indeed
$$
 \int j\cdot\nabla T=-J
$$
by incompressibility and no penetration. Testing with $T-(1-y)$, which vanishes on both walls, then gives $\int j_y=J$, with $j_y$ denoting its vertical component. Consequently for any periodic scalar $\beta$ with bottom value $L$ and top value zero,
$$
 J L=-\int j\cdot\nabla\beta
     =\int\nabla T\cdot\nabla\beta-\int T\,u\cdot\nabla\beta .       \tag{3}
$$
It suffices that $\beta-L(1-y)$ belong to the wall-zero $H^1$ space.

## 3. A weighted kinetic estimate

Temporarily take $0<\delta<1$, $L=\log(1/\delta)$, and $a>0$. Put
$$
 m=\max(y,\delta),\qquad b=a\sqrt m,\qquad R^2=b^2+\psi^2,\qquad
 I=\int\frac{|\nabla\psi|^2}{R^2}.
$$
The estimate we need is
$$
 I\le\frac{\pi P}{2a}\big(\sqrt{1+L}+\sqrt L\big)
   \le\frac{\pi P}{a}\sqrt{1+L}.                                     \tag{4}
$$

To prove it define $F(b,z)=b^{-1}\arctan(z/b)$. Then
$$
 F_z=\frac1{b^2+z^2},\qquad
 |F|\le\frac{\pi}{2b},\qquad |F_b|\le\frac{\pi}{2b^2}.
$$
For the last inequality, $-b^2 F_b=\arctan q+q/(1+q^2)$ with $q=z/b$. Its derivative in $q$ is $2/(1+q^2)^2$, and its limits are $\pm\pi/2$.

Apply the chain rule to $F(b(y),\psi)$ and integrate by parts. The vanishing of $\partial_n\psi$ at both walls is used here.
$$
 I=-\int F\,\Delta\psi-\int F_b\,b'\,\psi_y .
$$
The first term in absolute value is at most $\pi P\sqrt{1+L}/(2a)$ since $\int_0^1 m^{-1}\,dy=1+L$. The second in absolute value is bounded by
$$
 \frac{\pi}{4a}\int_{y>\delta}\frac{|\psi_y|}{y^{3/2}}
 \le\frac{\pi}{4a}\|\psi_y/y\|_2\sqrt L
 \le\frac{\pi P}{2a}\sqrt L .
$$
This proves (4). The continuous function $b$ is Lipschitz for each fixed $\delta$. The derivative used here has no interface mass.

## 4. A logarithmic multiplier and horizontal cancellation

Use in (3)
$$
 \boxed{\displaystyle
 \beta(x,y)=\log\frac{a^2+\psi(x,y)^2}{a^2m(y)+\psi(x,y)^2}.}          \tag{5}
$$
At the bottom $\psi=0$ so $\beta=L$. At the top $m=1$ so $\beta=0$ irrespective of $\psi$. In the following formula $e_y$ is the vertical unit vector.
$$
 \nabla\beta=
 \left(\frac{2\psi}{a^2+\psi^2}-\frac{2\psi}{R^2}\right)\nabla\psi
 -{\bf1}_{y>\delta}\frac{a^2}{R^2} e_y .
$$
The coefficient of $\nabla\psi$ has magnitude at most $2|\psi|/R^2\le2/R$ since $b\le a$. The explicit vertical coefficient has magnitude at most $1/y$ where present. Thus
$$
 \|\nabla\beta\|_2\le 2\sqrt I+\sqrt{\delta^{-1}-1}.                  \tag{6}
$$

The decisive step is to keep the sign of the advective term. Since $u\cdot\nabla\psi=0$,
$$
 u\cdot\nabla\beta
 =-{\bf1}_{y>\delta}\frac{a^2\psi_x}{R^2}
 =-\partial_x H,\qquad
 H={\bf1}_{y>\delta} a^2 F(b,\psi).
$$
The possible jump of $H$ lies on the line $y=\delta$ and only the $x$ derivative is taken. Hence
$$
 \|H\|_2^2\le\frac{\pi^2 a^2}4\int_\delta^1\frac{dy}{y}
 =\frac{\pi^2 a^2}4 L,\qquad
 -\int T\,u\cdot\nabla\beta=-\int H\,\partial_x T .                 \tag{7}
$$
This second integration by parts is what gives the full logarithmic gain. In particular no estimate on a horizontal mean of $\psi$ is needed.

Substitution in (3), followed by Cauchy–Schwarz and $J\ge1$ from the wall temperatures, yields
$$
 \sqrt J\,L\le
 2\left(\frac{\pi P\sqrt{1+L}}a\right)^{1/2}
 +\sqrt{\delta^{-1}-1}+\frac{\pi}2 a\sqrt L .                         \tag{8}
$$

## 5. Choosing the two parameters

Take $\delta=P^{-2/3}$, $L=\frac23\log P\ge1$, and $a=P^{1/3}L^{-1/6}$. Set $S=P^{1/3}L^{1/3}$. The three terms of (8) are bounded by
$$
 2\sqrt{\pi\sqrt2}\,S,\qquad S,\qquad (\pi/2) S,
$$
respectively, using $1+L\le2L$. Their coefficient sum is less than 7, for example by $\pi<22/7$ and $\sqrt2<10/7$. Division by $L$ and squaring prove (1). The choice is made from the allowed budget, so (1) is uniform over the entire admissible class. Nonnegativity now squeezes the requested ratio to zero.

## 6. Regularity and the lower comparison

The preceding calculation proves the card directly. For the finite-enstrophy formulation in Kumar (1.5), one may take $u\in H^1$ with zero trace and the corresponding weak temperature. The streamfunction is in $H^2$ and has constant traces and zero normal derivative. Subtract a smooth function of $y$ with matching constant values, flat near both walls. The remainder is in $H^2_0$ with periodic horizontal coordinate and can be approximated in $H^2$ by smooth periodic functions vanishing near both walls. For instance extend it by zero vertically, compress its vertical support slightly into the strip and mollify. Adding the profile back gives a smooth no-slip approximation. A scalar factor tending to one enforces the same positive budget if necessary.

For completeness, the weak temperature with the specified traces is unique by coercivity on the wall-zero space (the transport part is skew). The maximum principle, or testing with the negative part and the excess over one, gives $0\le T\le1$. For approximating velocities $u_n$ and temperatures $T_n$, test the difference equation with $T_n-T$ and integrate the discrepancy of the drifts by parts. This gives
$$
 \|\nabla(T_n-T)\|_2^2
 =\int T (u_n-u)\cdot\nabla(T_n-T)
 \le \|u_n-u\|_2\,\|\nabla(T_n-T)\|_2.
$$
Thus $J_n\to J$. This also transfers the known lower construction if its transitions are taken only in the energy class. More explicitly, the power constraint there is $\|\nabla u\|_2^2=P^2$, and their minimization parameter is $\epsilon=P^{-2}$. Via the stationary variational identity in §3 the upper estimate $C\epsilon^{1/3}\log^{4/3}(1/\epsilon)$ on the cost in (5.2) gives a lower estimate for $J-1$ of its reciprocal order. This comparison uses the two-dimensional steady no-slip fields of [Doering–Tobasco, Proposition 5.1 and its proof](https://arxiv.org/pdf/1712.08945), independent of the second horizontal variable. Fix the horizontal period to one in their horizontal mode selection. The threshold may depend on that fixed period. The construction yields $J\ge cP^{2/3}(\log P)^{-4/3}$ for all sufficiently large $P$ and some $c>0$.

## 7. Scope

Neither optimized prefactor nor uniqueness of designs is claimed. The multiplier depends on a single steady planar streamfunction. For time-dependent fields, testing the time-dependent heat equation involves an additional time derivative. In three dimensions a single scalar streamfunction need not have the two identities in (7). See [the averaged-current and time-variation consequences](mean.md) for necessary conditions on transport beyond the planar law and [the second proof](layers.md) for an alternative derivation.

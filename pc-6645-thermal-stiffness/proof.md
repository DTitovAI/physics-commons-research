# Thermal stiffness, entropy gradients and the zero-temperature boundary

## 1. Question and answer

[PC-6645](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6645) asks for physical conditions sufficient to deduce the derivative form of the third law from a common finite boundary entropy. Work per particle, fixing any other work variables. Use the standard simple-system entropy representation of [Lieb and Yngvason](https://arxiv.org/abs/cond-mat/9708200) and the boundary conclusion of [Wreszinski and Abdalla, Theorem 1.1](https://arxiv.org/pdf/0710.4918#page=6). All differentiations below take place at positive temperature.

Here are two sufficient tests, including a sharp worst-case threshold for power bounds. Use a positive-temperature single-phase Helmholtz chart with specific free energy $f(v,T)$, smooth enough for the derivatives used below (for example $C^3$). Write
$$
 s=-f_T,\quad p=-f_v,\quad c_v=T s_T,\quad K=v f_{vv}=-v p_v.
$$
Here $c_v$ denotes the heat capacity at constant specific volume, and $K$ the isothermal bulk modulus. Assume $c_v,K>0$ and $s(v,0)=s_0$ by continuous extension in temperature. Use a fixed interval $J=[v_*-r,v_*+r]\subset(0,\infty)$ in the chart. Constants are uniform there for sufficiently small $T>0$.

Suppose $0<c_v\le A T^a$ with $a>0$. Choose $b\ge0$. Either of the following additional hypotheses suffices when $a+b>1$.

* **Slope test.** $T K_T/v\le B T^b$ throughout $J$. The opposite bound $T K_T/v\ge-B T^b$ works as well. The subscript on $K$ means differentiation at fixed volume.
* **Increment test.** $|K(v,T)-K_0(v)|/v\le B T^b$ for some cold modulus $K_0$. In addition, $p(v_*,T)$ is convex or concave in $T$ at sufficiently low temperatures. Only this one isochore needs the shape condition.

In both cases, with $\gamma=\min\{a,(a+b-1)/2\}$,
$$
 |s_v(v_*,T)|=|p_T(v_*,T)|=O(T^\gamma).                         \tag{1}
$$
For each test the condition $a+b>1$ is sharp as a guarantee based on the stated powers. The rate is sharp too. When $a+b\le1$ some stable systems satisfying both tests' bounds fail the derivative conclusion. Without the shape assumption, even very fast power decay of the modulus change and heat capacity together need not suffice.

These are conditions on calorimetry and mechanical response. The slope test bounds how quickly stiffness can increase per logarithmic temperature interval. In its upper-bound form it places no extra lower bound on the softening rate. The increment test uses an elastic comparison to the cold curve and absence of repeated changes of bending of the pressure curve. Single-phase power expansions with regular differentiated remainders are one motivation. For instance a thermal potential $-A_0(v)T^{1+a}$ with smooth positive $A_0$ has $c_v$ of order $T^a$ and $T K_T/v=O(T^{1+a})$. The hypotheses do not require such an expansion.

## 2. Boundary estimate without interchanging derivatives and limits

For a differentiable function $g$ whose second derivative is bounded below by $-M$, the two Taylor inequalities with displacements $\pm l$, $0<l\le r$, imply
$$
 |g'(v_*)|\le \frac{\operatorname{osc}_J g}{l}+\frac{Ml}{2}.       \tag{2}
$$
Indeed add $M(v-v_*)^2/2$ to get a convex function and compare its tangent with each endpoint. Apply this to $-g$ for an upper curvature bound.

Under the slope test $s_{vv}=-K_T/v\ge-B T^{b-1}$. Integration at fixed volume from positive temperature down to the boundary gives
$$
 0\le s(v,T)-s_0=\int_0^T c_v(v,t)\,\frac{dt}{t}\le A T^a/a.
$$
This uses the common boundary value and integrability of the caloric envelope. Thus (2) is an explicit estimate with numerator $A T^a/a$ and $M=B T^{b-1}$. For $b<1+a$ use $l=T^{(1+a-b)/2}$ in fixed units for sufficiently small $T$. For $b\ge1+a$ keep $l=r$. This proves (1).

More generally if $c_v(v,t)\le c(t)$ and $D(T)=\int_0^T c(t)\,dt/t\to0$, the same proof works whenever $D(T)M(T)\to0$ for a bound on one sign of $K_T/v$. Take $l=\min\{r,\sqrt{D/M}\}$ when $M>0$. In the special case of uniform one-sided curvature control one needs only the common pointwise limit. For fixed $l$ use the values at $v_*,v_*\pm l$ directly, let $T\downarrow0$ and then $l\downarrow0$.

## 3. An independent test using finite temperature increments

Apply (2) to
$$
 g(v)=f(v,T)-f(v,T/2)+s_0T/2.
$$
Integration of the entropy bound gives $\operatorname{osc}_J g\le A T^{1+a}/(2a)$. The cold modulus cancels in $g''$, leaving $|g''|\le 2B T^b$. No derivatives of a limiting free energy are needed. With the same $l$ as above,
$$
 |p(v_*,T)-p(v_*,T/2)|
 \le \frac{A T^{1+a}}{2a l}+B T^b l=O(T^{1+\gamma}).
$$
The estimate also applies at $2T$. For a differentiable convex or concave pressure curve the derivative lies between the two adjacent secant slopes on $[T/2,T]$ and $[T,2T]$. This proves (1) again, using $p_T=s_v$ only at positive $T$.

## 4. Stable extensive realizations

We specify how all examples below define fundamental relations. Use $|x|=|v-v_*|<1$, $v_*=2$ and dimensionless variables. Let
$$
 f(v,T)=A_0(x)-s_0 T-B_0 T^{1+a}-\psi(x,T),\qquad
 A_0(x)=K_*x^2/2-P_*x .
$$
Additive energy constants are immaterial. We ensure that $|\psi_{xx}|$ and $|\psi_x|$ are bounded, $|\psi_T|+|T\psi_{TT}|\le C T^a$, and $\psi_{xT}>0$ for all $T>0$. Take $K_*$ larger than the bound on $|\psi_{xx}|$, $P_*$ larger than $K_*+\sup|\psi_x|$, and $B_0$ large enough that $a(1+a)B_0>C$. Then $K,p>0$, $c_v$ lies between two positive multiples of $T^a$, $s_v>0$, and $s\to s_0$ uniformly.

Set $u=f+Ts$. At fixed $v$, $u_T=c_v>0$, and in the examples $\psi\to0$ at zero. The energy ranges from $A_0(x)$ to infinity. Eliminating $T$ gives the specific entropy on the open convex epigraph $u>A_0(x)$. In the entropy representation $ds=(du+p\,dv)/T$. For variations in $(u,v)$ its Hessian quadratic form is
$$
 d^2s=-\frac{(du-u_v|_T\,dv)^2}{T^2 c_v}
      -\frac{f_{vv}}{T}(dv)^2 .
$$
This follows by differentiating $ds$ and using $u_v|_T=-p+Tp_T$. It proves strict concavity without imposing a fictitious bound on the mixed Helmholtz derivative. The extensive entropy $N s(U/N,V/N)$ is concave by the perspective construction and homogeneous of degree one.

For clarity one may order states and composites by this additive entropy. Consistency, splitting, stability under vanishing additions and the convex-combination property then follow from additivity, continuity and concavity. At fixed volume the entropy ranges over $(s_0,\infty)$, so adiabats are connected graphs with unique smooth supporting planes and irreversible changes are possible. Thermal joining maximizes summed entropy over energy splits, with a unique common positive temperature since $s_u=1/T$ and each temperature range is $(0,\infty)$. Splitting at the maximizing energies reverses that join. The same properties hold for thermal joins by summing the free energies at common temperature, using the sum of the heat capacities and the diagonal positive volume Hessian. Transversality follows by varying one volume in both directions at fixed positive temperature since $s_v>0$. This supplies simple thermodynamic models in the entropy representation, with no proposed microscopic Hamiltonian.

## 5. Sharpness for both tests

Write $w=T/(1+T)$. For $0\le b\le1+a$ set
$$
 q=(1+a-b)/2,\quad z=x/w^q,\quad
 \phi(z)=\frac{z}{\sqrt{1+z^2}},\quad
 \psi=w^{1+a}\phi(z).
$$
Then $\psi_{xx}=w^b\phi''(z)$ and $T\partial_T\psi_{xx}=T w' w^{b-1}(b\phi''-qz\phi''')$. Both are $O(T^b)$ at zero. With $h=(1+a)\phi-qz\phi'$,
$$
 \psi_T=w'w^a h,\qquad
 \psi_{xT}=w'w^{a-q} h'(z),\qquad
 h'=(1+a-q)\phi'-qz\phi''>0 .
$$
Here $\phi'=(1+z^2)^{-3/2}$ and $\phi''=-3z(1+z^2)^{-5/2}$. The functions $h,zh',\phi'',z\phi'''$ are bounded. Since $Tw'/w\le1$, $T|w''|$ is bounded and $w\le T$, the hypotheses on $\psi$ in §4 follow by differentiation. The increment bound holds with $K_0=vK_*$, including at $b=0$ as an order-one bound. At the distinguished volume
$$
 p_T=(1+a-q) w' w^{(a+b-1)/2}.
$$
This has the asserted sharp order. It is monotone for all sufficiently small $T$, since the logarithmic derivative of $w'w^\gamma$ is $(\gamma-2T)/(T(1+T))$. At $a+b=1$ the limit is one, and below that line it diverges. For instance $a=b=1/2$ gives a nonzero limit despite uniform convergence of both entropy and stiffness to their boundary values.

For $b>1+a$ use $\psi=xw^{1+a}$ instead. Its elastic change is zero, and $p_T=(1+a)w'w^a$ attains the exponent $a$ and is eventually monotone. Sharpness here refers to guarantees for the specified response classes. An individual substance can satisfy the limit with weaker bounds.

## 6. Why the increment test needs some regularity

We construct a smooth positive-temperature counterexample to dropping the shape hypothesis without replacement, for **any** $a>0,b\ge0$. Start with $\psi_0=xw^{1+a}$. Let $\chi$ be a fixed smooth radial cutoff on the plane, one up to radius $1/4$, zero from radius $1/2$ onwards, valued in $[0,1]$. Put
$$
 H_\eta(X,Y)=-\tfrac12\chi(X,Y)XY\log(X^2+Y^2+\eta^2),
 \qquad 0<\eta<1/4 .
$$
The function, first partials and pure second partials are uniformly bounded. Its mixed partial is uniformly bounded below and equals $\log(1/\eta)$ at the origin. Indeed, where $\chi=1$ write $R=X^2+Y^2+\eta^2$. The $XX$ derivative is $-3XY/R+2X^3Y/R^2$, and the $YY$ derivative has the swapped form. The $XY$ derivative is $-\tfrac12\log R-(X^2+Y^2)/R+2X^2Y^2/R^2$. On the cutoff annulus the logarithm and its first two derivatives are bounded uniformly. First partials near zero use boundedness of $r|\log r|$.

Take $T_j=2^{-j}$, $r_j=T_j/4$, $\lambda_j=T_j^{2+a+b}$ and $\eta_j=\exp(-1/\lambda_j)$. For sufficiently large $j_0$ define
$$
 \psi=\psi_0+\sum_{j\ge j_0}\lambda_j r_j^2
 H_{\eta_j}\left(x/r_j,(T-T_j)/r_j\right).
$$
The supports are disjoint in temperature, with $7T_j/8\le T\le9T_j/8$. The sum is locally finite at $T>0$. A bump adds at most $O(\lambda_j)$ to each pure second partial and $O(\lambda_j r_j)$ to each first partial. Its contribution to the mixed partial is at least $-C\lambda_j$, absorbed by $(\psi_0)_{xT}\asymp T^a$ on these supports. Thus §4 applies, with a stiffness change $O(T^{2+a+b})$ and heat capacity comparable to $T^a$. At $x=0,T=T_j$ the added mixed derivative is exactly one. At $x=0,T=3T_j/4$ it vanishes. Consequently $p_T=s_v$ has no limit at the chosen interior volume.

This separates bounds on the magnitudes of two responses from the needed boundary control. It does not contradict either sufficient test. The proof of the requested implication ends in §§2–3.

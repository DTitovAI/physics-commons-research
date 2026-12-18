# Quantitative Linden–Winter bounds with a small observed system

Denis Titov · Independent researcher · PC-2313

## 1. Results

The answer to the proposed **linear** bound is already negative. Kaced and Romashchenko's Claim 4 gives a binary obstruction, explicitly applied to this question in [Physics Commons #68](https://github.com/OpenRSI-Foundation/physics-commons/issues/68). Here we study the size of the remaining error. We allow growing local dimensions even as the three conditional mutual informations go to zero.

Use natural logarithms throughout. To apply a bound to data in bits, multiply all information inputs by $\ln 2$ and divide the resulting upper or lower bound by $\ln 2$. Put
$$
\begin{aligned}
x&=I(B:C|A),\qquad y=I(A:C|B),\qquad z=I(A:B|D),\\
g&=I(C:AB)-I(C:D)=H(C|D)-H(C|AB),\\
d&=\dim C,\qquad T=\sqrt{x}+\sqrt{y}+2\sqrt z .
\end{aligned}
$$
There is **no dimension dependence on $A,B,D$** in the following bounds.

**Theorem 1.** For arbitrary finite-dimensional quantum states, for every $0<\eta<1$,
$$
g\le \min(x,y)-\log(1-\eta)+2d\,T/\sqrt\eta . \tag{1}
$$
Consequently for $dT\le 2^{-3/2}$ one has $g\le\min(x,y)+4(dT)^{2/3}$, using $\eta=(dT)^{2/3}$ or the limit at zero. This is of order at most $(x+y+z)^{1/3}$ for fixed $d$.

**Theorem 2.** If $A$ or $B$ is classical in the joint state, or either marginal is maximally mixed, then
$$
g\le e+2d\,T . \tag{2}
$$
Take $e=y$ for the assumption on $A$ and $e=x$ for the assumption on $B$. If both apply take the smaller value. The systems other than a classical register may be fully quantum.

**Theorem 3.** Even for diagonal states with $C$ a single bit, $I(A:B|D)=0$ exactly and $x+y\le t$, the supremum of $g$ is at least $\sqrt t/256$ for every $0<t\le1/4$. In this fixed-output classical setting (2) therefore gives the sharp exponent $1/2$. This also determines that exponent for the union of the classes of Theorem 2 with fixed $d=2$. The alphabets of the other registers may grow. The exponent for unrestricted quantum inputs at fixed $d$ remains between $1/3$ and $1/2$ in this analysis.

## 2. A strip estimate and a common comparison

For a scalar function $F$ analytic and bounded on $0\le\Re w\le1/2$, extending across the boundary at zero, assume $F(0)=1$ and $\Re F(it)\le1$. With $w_t=1/2+it$ and the probability measure
$$
d\nu(t)=\frac{\pi\,dt}{2\cosh^2(\pi t)}
$$
one has
$$
\Re F'(0)\le2\int (\Re F(w_t)-1)\,d\nu(t). \tag{3}
$$
Indeed the right boundary Poisson kernel at real $u$ in this strip is $\sin(2\pi u)/[\cosh(2\pi t)+\cos(2\pi u)]$, by the map $w\mapsto e^{2\pi i w}$ to the upper half plane. Apply the Poisson formula to $\Re F-1$, omit the nonpositive left contribution, divide by $u$ and let $u\downarrow0$. The right kernel divided by $u$ is dominated by an integrable multiple of $1/\cosh(2\pi t)$ near zero in $u$ and tends to the density of $2\nu$.

We first work with full-rank states. Powers are spectral powers. Products use the written order, with identities on unused systems and the tensor factors permuted to common coordinates. For a state $\tau_{XYC}$ write
$$
G_{X,\tau}(w)=\tau_{XC}^w\tau_X^{-w}.
$$
On the imaginary line these are unitary. On the right boundary
$$
\operatorname{Tr}_C G_{X,\tau}^\dagger G_{X,\tau}=1_X,\qquad
\|G_{X,\tau}\|_\infty\le\sqrt d.
$$
The second fact follows from $M\le d\,(\operatorname{Tr}_C M)\otimes1_C$ for $M\ge0$, by pinching in a basis of $C$ and bounding each diagonal block by their sum. For that pinching inequality simply apply the squared triangle inequality to the sum of $d$ vectors obtained by applying $M^{1/2}$ to the components in the basis.

Apply (3) to
$$
F(w)=\operatorname{Tr}\tau_{XYC}^{1-w}G_{X,\tau}(w)\tau_{XY}^w.
$$
The left bound follows from unitarity and the trace-one state. The derivative at zero is $-I_\tau(Y:C|X)$. All functions of powers used here are bounded in the strip at fixed positive definite input. On the right $F$ is the Hilbert–Schmidt inner product of $\tau_{XYC}^{w_t}$ and $G_{X,\tau}(w_t)\tau_{XY}^{w_t}$, both of norm one, the latter by the partial trace identity. Thus
$$
\int \|\tau_{XYC}^{w_t}-G_{X,\tau}(w_t)\tau_{XY}^{w_t}\|_2^2\,d\nu(t)
\le I_\tau(Y:C|X). \tag{4}
$$

Take $\tau_{ABC}$ to be either $\rho_{ABC}$ or the state obtained by applying to $C$ the channel that replaces it by $1_C/d$ with probability $\eta$. Then $\tau_{AB}=\rho_{AB}$ and both conditional informations are bounded by their original values by data processing. With
$$
L(t)=G_{B,\tau}(w_t)-G_{A,\tau}(w_t)
$$
the triangle inequality in the Hilbert space of square-integrable matrices gives
$$
\left(\int\|L(t)(\rho_{AB}^{1/2}\otimes1_C)\|_2^2\,d\nu(t)\right)^{1/2}\le\sqrt x+\sqrt y . \tag{5}
$$
Here the rightmost unitary $\rho_{AB}^{it}$ drops out of the norm. The identity on $C$ in (5) is unnormalized.

## 3. A recovered state

Use (4) for $\rho_{DBA}$, with $D$ the conditioning system, $B$ the second register and $A$ in the role of $C$. Choose a parameter $v=1/2+it_0$ for which
$$
\|\rho_{ABD}^{v}-K\rho_{BD}^{v}\|_2^2\le z,\qquad K=\rho_{AD}^{v}\rho_D^{-v}.
$$
This choice exists since $\nu$ is a probability measure. The channel
$$
R(X)=K(1_A\otimes X)K^\dagger
$$
from $D$ to $AD$ is trace preserving by $\operatorname{Tr}_A K^\dagger K=1_D$ and sends $\rho_D$ to $\rho_{AD}$. Apply it to $\rho_{BCD}$ and discard $D$, denoting the result on the three remaining registers by $\sigma_{ABC}$. Thus $\sigma_{BC}=\rho_{BC},\ \sigma_A=\rho_A$ and $H_\rho(C|D)\le H_\sigma(C|A)$. Both amplitudes in the displayed norm have unit Hilbert–Schmidt norm. Their vectorizations purify states whose $AB$ marginals are $\rho_{AB}$ and $\sigma_{AB}$. In particular these marginals have purifications at vector distance at most $\sqrt z$.

Fix a purification $\phi$ of $\sigma_{ABC}$ on a sufficiently enlarged space. Viewing $C$ as part of the purifying system for $AB$, choose a purification $\psi$ of $\rho_{AB}$ there with $\|\phi-\psi\|\le\sqrt z$. This uses the freedom to apply the same isometry to the purifying side of the preceding two vectorizations, as follows from Schmidt decomposition. The $ABC$ marginal of $\psi$ need not equal $\rho_{ABC}$. It is bounded above by $d\,\rho_{AB}\otimes1_C$ by the pinching bound. Consequently (5), $\|L(t)\|_\infty\le2\sqrt d$ and the triangle inequality give
$$
\left(\int\|L(t)\phi\|^2\,d\nu(t)\right)^{1/2}\le\sqrt d\,T . \tag{6}
$$
The parameter in the recovery channel is now fixed, independent of the integration in (6).

## 4. General inputs

Use the depolarized $\tau$ and consider
$$
J(w)=\operatorname{Tr}\sigma_{ABC}G_{A,\tau}(w)^{-1}G_{B,\tau}(w).
$$
It satisfies the left boundary condition in (3). Since $\sigma_A=\tau_A$ and $\sigma_{BC}=\rho_{BC}$, its derivative is
$$
J'(0)=H_\sigma(C|A)-H_\rho(C|B)
   +D(\sigma_{AC}\Vert\tau_{AC})-D(\rho_{BC}\Vert\tau_{BC}).
$$
Here $D$ denotes quantum relative entropy. The first divergence is nonnegative, and the second is at most $-\log(1-\eta)$ by operator monotonicity of the logarithm since $\tau_{BC}\ge(1-\eta)\rho_{BC}$. Also $H_\rho(C|B)-H_\rho(C|AB)=y$.

On the right boundary
$$
G_{A,\tau}^\dagger G_{A,\tau}
=\rho_A^{-\bar w_t}\tau_{AC}\rho_A^{-w_t}\ \ge\ (\eta/d)1,
$$
so the inverse has norm at most $\sqrt{d/\eta}$. In $J(w_t)-1$ we have exactly $G_{A,\tau}^{-1}L(t)$ inside the expectation. Hence (3) and (6) give
$$
J'(0)\le 2\sqrt{d/\eta}\int\|L(t)\phi\|\,d\nu(t)\le2d\,T/\sqrt\eta .
$$
Using data processing from Section 3 yields (1) with $y$. Swapping $A,B$ throughout gives the other choice. The stated small-error version follows from $-\log(1-\eta)\le2\eta$ for $\eta\le1/2$.

## 5. The square-root case

Use $\tau=\rho$ without depolarization. Suppose $\rho_A\otimes1_C$ commutes with the recovered $\sigma_{AC}$. This is automatic if $\rho_A$ is maximally mixed. It also holds if $A$ is a classical register, since in this case $K$ is block diagonal in the same basis of $A$, and $R$ has block diagonal output there.

Change the left comparison factor, defining
$$
J_*(w)=\operatorname{Tr}\sigma_{ABC}G_{A,\sigma}(w)^{-1}G_{B,\rho}(w).
$$
Now $J_*'(0)=H_\sigma(C|A)-H_\rho(C|B)$. On the right replace $G_{B,\rho}$ by $G_{A,\rho}+L(t)$. The term without $L$ is
$$
\operatorname{Tr}\sigma_{AC}\rho_A^{w_t}\sigma_{AC}^{-w_t}
                    \rho_{AC}^{w_t}\rho_A^{-w_t}
=\operatorname{Tr}\sigma_{AC}^{1-w_t}\rho_{AC}^{w_t}.
$$
The equality uses the commutation just stated. Its modulus is at most one by Hilbert–Schmidt Cauchy–Schwarz. Further,
$$
\|(G_{A,\sigma}(w_t)^{-1})^\dagger\phi\|^2
=\operatorname{Tr}\sigma_{AC}\rho_A^{w_t}\sigma_{AC}^{-1}\rho_A^{\bar w_t}
=d.
$$
Thus the term containing $L(t)$ has modulus at most $\sqrt d\,\|L(t)\phi\|$. Equations (3) and (6) yield $J_*'(0)\le2dT$. This proves (2) with $e=y$. Interchanging $A,B$ gives the other assertion.

For general ranks take a mixture of the original state with a vanishing weight of the fully mixed state in the same finite dimensions. This preserves the hypotheses in the statement of Theorem 2. Ordinary finite-dimensional continuity of entropy gives (1) for every fixed $\eta$ and gives (2) directly. No inverse at a zero eigenvalue is required.

## 6. Sharpness by two noisy observations of a cycle

Let $m\ge6$ be an integer, $D$ uniform modulo $m$, and $U,V$ independent fair bits independent of $D$. Use
$$
 A=D+U,\quad B=D+V \pmod m,\qquad
 \theta_i=2\pi i/m,\quad u=\sin(\pi/m),\quad a=1/8 .
$$
Set $f_i=1/2+a\cos\theta_i$ and $q_i=-\sin(\theta_i+\pi/m)$. Define a bit $C$ by
$$
 \Pr(C=1\mid D=i,U,V)=f_i+a(U+V-1)q_i.
$$
The probabilities lie in $[1/4,3/4]$. This is a diagonal quantum state and $z=0$ by conditional independence. The posterior given $D=i$ is $f_i$. When $A\ne B$ the pair determines $D$ and the posterior is also $f_D$. When $A=B=i$ the two possible hidden vertices are equiprobable. The posterior is
$$
 b_i=(f_i+f_{i-1})/2+a u\cos\theta_i ,
$$
by the sine subtraction identity. Indeed the cases $(U,V)=(0,0)$ and $(1,1)$ contribute $-q_i$ and $q_{i-1}$ respectively.

Use $\langle\cdot\rangle$ for the uniform average over $i$, and $h$ for binary entropy. Since the diagonal has probability $1/2$ and the index is uniform on it,
$$
 g=\tfrac12\langle h(f_i)-h(b_i)\rangle
 \ \ge\ \tfrac12\langle-h'(f_i)(b_i-f_i)\rangle .
$$
Now $b_i-f_i=a(u-u^2)\cos\theta_i+(a/2)\sin(2\pi/m)\sin\theta_i$. The sine term cancels under reflection. Since $-h''(p)=1/[p(1-p)]\ge4$, one has $-h'(f_i)\cos\theta_i\ge4a\cos^2\theta_i$. The squared cosine has mean $1/2$, so
$$
 g\ge a^2u(1-u)\ge u/128 .
$$

For every pair in the support the posterior differs from $f_A$ and from $f_B$ by at most $2au=u/4$, using $|f_i-f_{i-1}|\le2au$. The conditional information $x$ is the expected divergence of the posterior given both observations from that given $A$ alone. Replacing the latter by any predictor from $A$, here $f_A$, can only increase this expected divergence by the chain rule. Bernoulli divergence satisfies $D(p\Vert q)\le(p-q)^2/[q(1-q)]$ by $\log v\le v-1$. Since $f_A\in[1/4,3/4]$, this gives $x\le u^2/3$, and likewise $y\le u^2/3$.

For $0<t\le1/4$ take $m=\lceil\pi/\sqrt t\rceil$. Then $\sqrt t/2\le 2/m\le u\le\sqrt t$. This proves Theorem 3. In contrast to a bound involving the size of $A$ or $B$, (2) still has a fixed coefficient along the entire family.

The result concerns an information deficit. It does not claim trace-norm proximity to a state satisfying all three Markov conditions exactly.

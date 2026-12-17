# When a polymer shear profile forces positive fluctuation power in a pipe

Denis Titov · Independent researcher · PC-4594 · written partial result

## 1. What is observed

Take fully developed statistically stationary incompressible flow in a circular no-slip pipe, periodic axially, with radius, friction velocity and density one. Assume a constant pressure force $2e_z$, smooth fields, finite averages, and valid integrations and stationary balances below. The mean is $U(r)e_z$. Overbars denote the mean at fixed radius in the local cylindrical frame, and primes departures. Write $\langle\cdot\rangle$ for the additional normalized area average with measure $2r\,{\rm d}r$. Set
$$
 N=Re_\tau,\quad \nu=1/N,\quad \lambda=Wi_\tau>0,\quad
 \mu=\chi\nu,\quad K=\mu b,\quad M=\mu/\lambda .
$$
Time is in radius over friction velocity, $\lambda$ is the relaxation time in those units. The stress prefactor $\mu>0$ is proportional to concentration at fixed molecular parameters. The extensibility parameter $b>3$ bounds the trace of the conformation. These choices specify how to convert data before using any threshold.

Use $G_{ij}=\partial_j u_i$, solvent force $\nu\Delta u$, polymer force $\nabla\cdot T$, and
$$
 S=-U'(r),\quad R=\overline{u'_z u'_r},\quad t=-\overline{T_{zr}},\qquad
 \nu S+R+t=r. \tag{1}
$$
The last equality is integrated axial momentum. With outward radial velocity the conventional positive production is $P=\langle S R\rangle$. Let
$$
 W=\langle S t\rangle,\quad Y=\langle |t|\rangle,\quad V=\langle t^2\rangle,\quad
 X^2=\langle |G'|_F^2\rangle,\quad
 \Pi=-\langle T':G'\rangle.
$$
The task asks about $\Pi$. One can use measurements of $S,R$ alone and infer $t$ by (1), or use $S,t$ and infer $R$. A velocity profile alone does not separate the two stresses.

## 2. Two choices of the fixed law

The same estimates hold for either system below, without stress diffusion, in its own normalization. The conformation $C$ is symmetric positive definite with trace below $b$. In both cases
$$
 D_t C=GC+CG^\top-T/\mu,\qquad T+M\,\mathrm{Id}\succeq0. \tag{2}
$$
Here $D_t$ is the material derivative. Averaging the fluctuation energy equation and the polymer free energy gives
$$
 \nu X^2=P+\Pi,\qquad D_p=\langle T:G\rangle=W-\Pi,\qquad
 D_p+\nu X^2=P+W. \tag{3}
$$
Indeed the mean shear term in the fluctuating equation is $-R U'$ and polymer force does work $-\langle T':G'\rangle$. The pressure, transport and wall terms integrate to zero. We detail the constitutive part because using the full stress work in place of the fluctuating work would reverse the interpretation.

**FENE-P.** Let $f_C=(b-3)/(b-\operatorname{tr} C)$, $T=M(f_C C-\mathrm{Id})$, $B=f_C\mathrm{Id}-C^{-1}$. Take (2) as the evolution. Material differentiation of
$\frac M2[-(b-3)\log(1-\operatorname{tr} C/b)-\log\det C]$
gives $T:G-d_p$ with $d_p=\mu\,\operatorname{tr}(B C B)/(2\lambda^2)$. In particular $D_p=\langle d_p\rangle$. For any real matrix $L$, Cauchy–Schwarz on $B C^{1/2}$ and $L C^{1/2}$ gives
$$
 |T:L|\le \sqrt{2 K d_p}\,\|L\|_{\rm op}. \tag{4}
$$

**Kinetic FENE.** At each point let $p$ be a probability density on $|q|<\sqrt b$ transported by the solvent with configuration generator
$$
 Gq\cdot\nabla_q+\frac1{2\lambda}(\Delta_q-f(q)q\cdot\nabla_q),
 \quad f(q)=(1-|q|^2/b)^{-1}.
$$
Write $E_p$ for configuration expectation. Set $C=E_p qq^\top$, $T=M(E_p f qq^\top-\mathrm{Id})$. Testing with $qq^\top$ gives (2). Assume zero configuration flux and sufficient decay for all boundary terms in configuration space to vanish. For $p_0$ proportional to $(1-|q|^2/b)^{b/2}$, put $v=\nabla_q\log(p/p_0)$. Integration by parts gives $T=M E_p vq^\top$. Differentiating $M E_p\log(p/p_0)$ gives $T:G-d_p$ with $d_p=\mu E_p|v|^2/(2\lambda^2)$. Cauchy–Schwarz and $E_p|q|^2<b$ give (4). This continuum law has no centre-of-mass diffusion or extra bead inertia.

## 3. A two-sided test from mean profiles

Define
$$
 J=3M+\sqrt{2K(P+W)},\qquad
 A_*=\frac{J-\sqrt{J^2-4Y^2}}2,\qquad
 x_*=\frac{(A_*-2M)_+}{2K}.
$$

**Theorem 1.** Any flow as above has $P+W\ge0,\ J\ge2Y$, and
$$
 \boxed{\quad \nu x_*^2-P\ \le\ \Pi\ \le\ W-2V/K .\quad} \tag{5}
$$
Thus for $P>0$, the tests $\nu x_*^2\ge(1+c)P$ and $W-2V/K\le C_0 P$ certify $cP\le\Pi\le C_0P$ with chosen $0<c\le C_0$. If only the first test holds, it certifies at least that fraction. If $W-2V/K\le0$, positive net power is impossible. Reversed endpoints exclude the inputs under the model. For $P=0$ (5) still tests absolute power.

*Proof.* Apply (4) to the symmetric matrix with $zr,rz$ entries $-1/2$ in the local frame, all others zero. Its operator norm is $1/2$. Averaging with Jensen gives $D_p\ge 2V/K$, hence the upper bound. Taking $L=\mathrm{Id}$ gives $\langle\operatorname{tr} T\rangle\le\sqrt{2K D_p}$.

Let $Q=\mathrm{Id}-e_z e_z^\top$ be the **constant Cartesian** transverse projector. Define
$$
 A=\langle Q:(T+M\,\mathrm{Id})\rangle,\qquad
 B_z=\langle T_{zz}+M\rangle .
$$
The mean shifted stress is positive semidefinite. At each radius, the squared shear $t^2$ is at most the product of its radial and axial diagonal entries. The radial one is at most the transverse trace. Cauchy–Schwarz in radius gives $Y^2\le A B_z$. By (3) and the trace bound, $A+B_z\le J$. Thus $Y^2\le A(J-A)$ and $A\ge A_*$. No assumption on the sign of $t$ is necessary.

Contract (2) with $Q$, then integrate. The left side averages to zero. Since $Q\bar G=0$, the mean axial shear makes **no** contribution to the transverse balance. Hence
$$
 A-2M=2\mu\langle Q:G'C\rangle
 \le 2\mu X\langle |QC|_F^2\rangle^{1/2}\le 2K X. \tag{6}
$$
The last inequality uses $|C|_F\le\operatorname{tr} C<b$. A test with $e_r e_r^\top$ alone would introduce a transport term from the rotating basis. Combining (6) with (3) proves the lower bound. $\square$

For a direct threshold without radicals in $A_*$, set $x_c=\sqrt{(1+c)P/\nu}$, $a_c=2M+2Kx_c$. If $a_c<J/2$ and $a_c(J-a_c)<Y^2$, then $\Pi>cP$. At fixed profiles $S,R$ and fixed $N,\chi,b$, increasing $\lambda$ decreases $M$, decreases $J$, and increases the required $A_*$ wherever feasible. This is a monotonicity of the **test**. The profiles themselves may change with $\lambda$.

A refinement uses the candidate value $x$ of $X$. Retain only $0\le \nu x^2\le P+W-2V/K$. Put
$$
 J_x=3M+\sqrt{2K(P+W-\nu x^2)},\qquad
 a_x=\min(2M+2Kx,J_x/2).
$$
Then $Y^2\le a_x(J_x-a_x)$ is necessary, by maximizing over the possible transverse trace. This one-dimensional check can exclude additional values of $\Pi=\nu x^2-P$. Passing it is not sufficient for existence.

## 4. Conditional parameter regions, with the production and shear on the same profiles

Take an inferred viscosity $t/S=\nu h(r)$ and write $R/S=\nu j(r)$ on the sheared set. Equation (1) gives exactly
$$
 s=\nu S=\frac{r}{1+h+j},\quad t=hs,\quad R=js,\quad
 p=\nu P=\langle js^2\rangle,\quad w=\nu W=\langle hs^2\rangle.
$$
Write $k=K/\nu=\chi b$ and $m=M=\chi/(N\lambda)$. Then
$J=3m+\sqrt{2k(p+w)}$, and (5) becomes
$$
 \frac{(A_*-2m)_+^2}{4 k^2}-p\ \le\ \nu\Pi\ \le\ w-2V/k. \tag{7}
$$
All inputs in this section are specified mean profiles, not simulated solutions.

**An excluded finite window.** For $h=0.4+0.3(1-r^2)$ and $j=0.1(1-r^2)^3$, take $b=100,\ 0.011\le\chi\le0.012,\ N\lambda\ge500$. The reduced scalar test on these data implies
$$
 \tfrac12 P < \Pi < 10P,\qquad P>0. \tag{8}
$$
Indeed $1.1\le k\le1.2$ and $m\le0.000024$. The lower bound is weakest at the largest $m,k$, since $A_*$ decreases as $J$ increases. The upper bound is largest at the largest $k$. Outward rational integration in `check.py` proves
$$
 0.00187<p<0.00189,\quad 0.10895<w<0.10901,\quad
 0.22455<Y<0.22462,\quad 0.05467<V<0.05473.
$$
The reduced inequalities force (8) and even allow the value $\Pi=4P$ at $k=1.2$. This is only a consistency check on (7). **No flow in the stated class realizes these profiles in the stated window.** I withdraw the interpretation of this example as illustrating coexistence.

**Why the window is empty.** The following argument and the exclusion are due to [DelicateNorman in review #2462](https://github.com/OpenRSI-Foundation/physics-commons/issues/2462). Here are details and an independent arithmetic check. Use local cylindrical components before averaging, put $H=\langle C/b\rangle$, $e=(e_r-e_z)/\sqrt2$, $\rho_e=e^\top H e$, and $\sigma^2=2K D_p$. In this example $t\ge0$. The averaged shifted stress has a positive semidefinite radial/axial block with off-diagonal $-Y$, so its trace is at least $2Y$ and $\langle e^\top T e\rangle\ge 2Y-M$. Retaining the direction $e$ in (4) gives $|e^\top T e|^2\le 2\mu d_p e^\top C e$ by vector Cauchy–Schwarz in FENE-P and by the same estimate in the configuration integral in kinetic FENE. Thus $(2Y-M)^2\le\sigma^2\rho_e$ here.

The mean fluctuation gradient vanishes componentwise even with the cylindrical connection terms. Subtracting the fixed local-component matrix $H$ inside the average in (6) yields
$$
 A-2M\le 2K X\sqrt{\mathcal V},\qquad
 \mathcal V=\langle |Q(C/b-H)|_F^2\rangle
 \le \mathrm{tr}(QH)-|QH|_F^2=\tfrac12-|QH-Q/2|_F^2.
$$
This uses $(C/b)^2\preceq C/b$. If $\rho_e\ge a>1/2$, then $H_{\theta\theta}\le1-a$ and $-H_{rz}\ge a-1/2$ by the trace bound. Those entries already yield $\mathcal V\le2a(1-a)$.

Set $c=\Pi/P$ and cover (8) with the 19 closed half-unit bins $[l,d]$ from $1/2$ to $10$. With the preceding boxes use $k_u=1.2$, $m_u=0.000024$, $y=0.22455$ and
$$
 L=2k_u(w_u-l p_l),\quad J'=3m_u+\sqrt L,\quad
 a=(2y-m_u)^2/L,\quad
 U=2m_u+2k_u\sqrt{(1+d)p_u\,2a(1-a)}.
$$
Indeed $\sigma^2=2k(w-cp)\le L$, $(\nu X)^2=(1+c)p$, so $\rho_e\ge a$ and $A\le U$. The trace estimate using actual dissipation gives $Y^2\le A(J'-A)$. In [exclude.py](exclude.py) both roots are bounded upward with rational numbers. For these upper bounds every bin has $1/2<a<1$, $2U<J'$ and $y^2-U(J'-U)>1/500$. Monotonicity on $[0,U]$ contradicts the trace estimate throughout. The argument concerns precisely this window.

**A published profile shape.** Serafini et al. [equations (6)–(7) and discussion of Fig. 3](https://arxiv.org/abs/2503.13168) motivate the idealized input $h=11(1-r),\ j=0$ on the entire radius. Their data and model are not assumed to obey this idealization exactly. Here $P=0$ and the necessary condition for $\Pi>0$ is
$$
 \chi b>2V/w,\qquad 4.0121<2V/w<4.0123. \tag{9}
$$
The check integrates this profile directly. Conversely at $k=8,\ m\le10^{-3}$, (7) forces $\nu\Pi>0.00009$ if the profile is realized. This is a conditional test in the two stated laws. It is not a fit of our parameters to their Lagrangian simulation. For a profile of **combined** viscosity $h+j$, a separate Reynolds stress measurement is necessary before applying (9).

## 5. A high-Reynolds-number restriction

Let $y=(1-r^2)/2$, which agrees to first order with wall distance. Let $a>0$, $c_0\ge0$, and prescribe
$$
 t=(c_0/N+a y)S,\qquad R=\rho_N y^3 S,\qquad
 S=\frac{r}{(1+c_0)/N+a y+\rho_N y^3}
$$
with $\rho_N\ge0$ tending to zero. This extrapolates an **outer** viscosity slope in friction units, a different scaling from the fixed viscosity ratio in (9). Then
$$
 Y\longrightarrow2/3,\qquad V\longrightarrow1/2,\qquad
 W\sim(2/a)\log N,\qquad P=\rho_N(1/(12a^2)+o(1)).
$$
Indeed $t\le r$ converges to $r$ away from the wall. The production integral divided by $\rho_N$ has integrand bounded by $2(1-2y)y/a^2$ on $[0,1/2]$ in the $y$ variable and tends to that integrand. For the work, the $\rho_N$ term changes the denominator by a uniformly vanishing relative amount. The $c_0/N$ numerator contributes $O(1)$ to the integral. Replacing $1-2y$ by one in the remaining numerator also costs $O(1)$. The integral of $2ay/((1+c_0)/N+ay)^2$ gives the asserted logarithm.

Thus even **existence** of such a family demands
$$
 \liminf_{N\to\infty}\frac{\chi b\log N}{N}\ \ge\ a/2, \tag{10}
$$
since $2V/K\le D_p\le W+P$. Fixed $\chi,b$ cannot sustain this particular extrapolation to arbitrarily large $N$. This is not a prohibition of drag reduction in general.

Conversely suppose $K\log N\to k_0\in[a/2,\infty)$ finite, $M\to0$, and $\rho_N\sim\rho_0(\log N)^2/N$ with $\rho_0>0$. Allow a family of material parameters within the chosen law for this conditional limit. Now $J\to2\sqrt{k_0/a}$, so (5) yields
$$
 \liminf\frac{\Pi}{P}\ \ge\
 \frac{3a^2}{k_0^2\rho_0}
 \left(\sqrt{k_0/a}-\sqrt{k_0/a-4/9}\right)^2-1 . \tag{11}
$$
In particular sufficiently small $\rho_0$ forces at least any specified positive multiple of production. This last bound is one-sided. The separate example (8) has an empty feasible set, as shown in §4. No existence or universality of the wall law, and no map of the selected profiles from $N,\lambda,\chi$ alone, is claimed.

## 6. An exclusion test and robustness to uncertain data

Completing the square in (5) gives
$$
 \Pi\le \tfrac K8\langle S^2\rangle
       -\tfrac2K\langle(t-KS/4)^2\rangle .
$$
Also $P+W=\langle S(r-\nu S)\rangle\ge0$, so $\langle S^2\rangle^{1/2}\le1/(\sqrt2\,\nu)$ by Cauchy–Schwarz. Thus $\nu\Pi\le\chi b/16$, independent of the measured stress profile. If a comparison requires $P\ge p_0/\nu$ and $\Pi\ge cP$ with $p_0,c>0$, then $\chi b\ge16c p_0$ is necessary at every $\lambda$. A negative upper endpoint in (5) has a different meaning from an empty feasible interval. The latter contradicts the proposed data or assumptions.

For noisy profiles one can bound $P,W,V,Y$ by enclosures using (1) pointwise and integrating in radius. For example in the units of (7), take upper bounds $p_u,w_u,k_u,m_u$ and lower bounds $Y_l,V_l\ge0$ with fixed positive $k_u$. For feasible data put $J_u=3m_u+\sqrt{2k_u(p_u+w_u)}$. If $0\le a<J_u/2$ and $a(J_u-a)<Y_l^2$, then every admissible transverse trace exceeds $a$ by the concavity argument of Theorem 1. It follows that
$$
 (a-2m_u)_+^2/(4k_u^2)-p_u\le\nu\Pi\le w_u-2V_l/k_u .
$$
Using a bound on $Y$ alone in place of $V$ in this last inequality requires the appropriate square, $V\ge Y^2$. These are worst-case enclosures. No measurement uncertainty is inferred from a simulation figure.

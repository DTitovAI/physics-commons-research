# What the cutoff profile forces at fixed depth in three isotropic Vlasov models

## Results and scope

**Partial result.** Theorem 2 concerns Newtonian and relativistic Vlasov–Poisson and Einstein–Vlasov. For any prescribed physical depth $k>0$, the cutoff behaviour forces finite radius for every continuation exactly when
$$
J=\int_{0+}\phi(\eta)\eta^{-5/2}\,d\eta=\infty .
$$
When $J$ is finite, for each such $k$ we construct two profiles agreeing with the prescribed profile on a common neighbourhood of zero. One produces a finite radius, the other an infinite radius. Both have finite total mass and a regular centre at depth $k$. The construction matches a translated compact core to a finite-mass exterior, then rescales to restore the exact cutoff profile.

Theorem 1 reformulates the positive cases by a countable search for finite certificates in linear moments. A successful certificate verifies a given pair. On a negative input the search need never terminate. Formula (4) restates the all-depth condition by countably many covering tests.

Theorem 2 quantifies over continuations. Convergence of $J$ does not decide the outcome for a specified full profile at a specified depth. In particular, Newtonian power profiles with exponent strictly between $3/2$ and $7/2$ have finite $J$ and finite radius at every positive depth. The general profile classification requested in PC-2447 remains open here. Section 4 distinguishes the physical radius in relativistic Vlasov–Poisson from a zero of the unshifted potential.

Qingyun Qian’s [#7059](https://github.com/OpenRSI-Foundation/physics-commons/issues/7059) uses nested quadratures in the [version compared before submission](https://github.com/QingyunQian/OpenProblemHunter/blob/c49409e3fdac2f8aa5f93e6294b9d606a73c66a5/problems/PC-002447-result/proof.md). The [revised version](https://github.com/QingyunQian/OpenProblemHunter/blob/feeb457596e328e4c5714440285e1d0ab21ae273/problems/PC-002447-result/proof.md) also uses polynomial certificates on boxes and proves sufficiency of the divergent microscopic integral for all three systems. Theorem 1 below uses rational bands instead. The distinct contribution of Theorem 2 is the matching argument for the convergent case with the same cutoff behaviour and central depth fixed in advance.

Here and throughout, a finite-radius answer includes finite total mass. The question about necessary and sufficient conditions is discussed in [Rein (2023), just before Proposition 3.1](https://arxiv.org/pdf/2305.02098#page=15). For the radial reduction, power-law sufficient conditions and earlier limitations of purely local criteria see [Ramming and Rein, §§1–4](https://arxiv.org/abs/1203.2590). We do not claim an elementary closed formula or a finite decision procedure in both directions.

## 1. Depth conventions and kernels

Use the assumptions in the question on $\phi$. Write $k$ for the central value of the physical relative potential $y$. In Newtonian Vlasov–Poisson (VP), special-relativistic Vlasov–Poisson (RVP) and Einstein–Vlasov (EV) respectively use
$$
 y=E_0-U,\qquad y=E_0-U-1,\qquad y=\log E_0-\mu .
$$
The RVP energy in the question includes the unit rest energy. Consequently the raw variable $E_0-U$ at the matter boundary equals **one**. We use the convention of [Ramming and Rein, §2.1.2](https://arxiv.org/pdf/1203.2590#page=9). Section 4 gives the translation for the raw $\kappa$ in the question and even for a literal first zero of the raw variable.

Set $h(t)=\phi(t)$ for VP and RVP, and $h(t)=\phi(1-e^{-t})$ for EV. Define the mass or energy density $g$ and the pressure term $P$ by
$$
 (g(y),P(y))=4\pi\int_0^y h(t)(K_g(y-t),K_P(y-t))\,dt\qquad (y>0)
$$
and zero for $y\le0$. The kernels for $x\ge0$ are

| Model | $K_g(x)$ | $K_P(x)$ | $\sigma$ |
|---|---|---|---|
| VP | $\sqrt{2x}$ | $0$ | $0$ |
| RVP | $(1+x)\sqrt{x(2+x)}$ | $0$ | $0$ |
| EV | $e^{3x}\sqrt{e^{2x}-1}$ | $e^x(e^{2x}-1)^{3/2}/3$ | $1$ |

Here $P$ denotes only the pressure used in the **field equation**. For momentum magnitude $q$ set $x=q^2/2,\sqrt{1+q^2}-1,\log\sqrt{1+q^2}$ respectively. Substituting in $q^2\,dq$ gives the first two rows. For EV multiply the measure by $\sqrt{1+q^2}$ for energy density and by $q^2/(3\sqrt{1+q^2})$ for pressure. In all cases $t=y-x$.

The kernels vanish at zero and have locally integrable nonnegative first derivatives. Thus $g,P$ are nondecreasing and locally $C^1$ even across zero, $g>0$ on positive arguments, and $0\le P\le g$. These facts require no monotonicity of $\phi$. For EV also $P'=g+P$.

The field equations and their regular form with $z=r^2$, $Y(z)=y(r)$, are
$$
 m'=4\pi r^2g(y),\qquad -y'=\frac{m/r^2+4\pi rP(y)}{1-2\sigma m/r},\qquad m(0)=0,\quad y(0)=k>0,
$$
$$
 A(z)=\frac{m(r)}{r^3}=4\pi\int_0^1 t^2g(Y(zt^2))\,dt,\qquad
 -Y'(z)=F(z,A(z),Y(z))=\frac{A(z)+4\pi P(Y(z))}{2(1-2\sigma z A(z))}.             \tag{1}
$$
Derivatives in (1) are in $z$. The averaging map is Lipschitz on bounded sets in the uniform norm. Near zero the integral equation for $Y$ is a contraction on a small closed ball about $k$ on a short interval, since the denominator starts at one. This gives uniqueness and continuous dependence, also for uniformly convergent locally uniformly Lipschitz moment functions. Ordinary continuation away from zero suffices. While $Y>0$, both $Y$ and its density average $A$ decrease. At a hypothetical first finite horizon the denominator is Lipschitz up to that radius because $g$ is bounded. It would vanish at most linearly in the sense $0<1-2m/r\le C(R-r)$. The numerator is bounded below by a positive constant there, forcing an infinite drop, impossible before or at a first zero.

A first zero $R$ is transverse with $0<M=m(R)<\infty$. Continue in vacuum using
$$
 D_\sigma(M,r)=
 \begin{cases}M/r&\sigma=0,\\ -\tfrac12\log(1-2M/r)&\sigma=1.\end{cases}
$$
Then $y(r)=D_\sigma(M,r)-D_\sigma(M,R)$ outside. Fixing the potential to vanish at infinity or the lapse to tend to one fixes $E_0$. If no zero occurs, $y\downarrow0$ since a positive limit would imply cubic mass growth and an unbounded drop or a horizon. At every finite radius the density in that case is positive.

## 2. A countable certificate reformulation

List once and for all every choice of rational numbers
$$
 0=r_0<\cdots<r_n,\qquad 0<l_i<u_i,\qquad
 l_i>l_{i+1},\quad u_i>u_{i+1},\quad n\ge1 .
$$
Use $z_i=r_i^2$, $\Delta_i=z_{i+1}-z_i$, $\alpha_i=(l_i-l_{i+1})/\Delta_i$, $\beta_i=(u_i-u_{i+1})/\Delta_i$. For $i>0$ set
$$
 (a_i,b_i)=\frac{4\pi}{3r_i^3}\sum_{j<i}(r_{j+1}^3-r_j^3)\big(g(l_{j+1}),g(u_j)\big),\qquad
 b_0=4\pi g(u_0)/3.
$$
Keep the interval $(l_0,u_0)$ exactly when, for every $0\le i<n$,
$$
 \begin{aligned}
  1-2\sigma z_{i+1}b_i&>0,\\
  2\alpha_i(1-2\sigma z_{i+1}b_i)&>b_i+4\pi P(u_i),\\
  2\beta_i(1-2\sigma z_i a_{i+1})&<a_{i+1}+4\pi P(l_{i+1}),
 \end{aligned}                                                       \tag{2}
$$
and the final test is met,
$$
                      u_n<z_n a_n .                                  \tag{3}
$$
All heights, nodes and coefficients are specified independently of the input. For a fixed list these are strict affine inequalities on $\phi$.

**Theorem 1.** A configuration with depth $k$ has finite radius and finite mass if and only if $k$ belongs to the union of the kept intervals. The requirement that every positive depth work can equivalently be written as
$$
 \bigcap_{j\ge1}\quad\bigcup_{\mathcal L\ \mathrm{finite},\ [1/j,j]\subseteq\bigcup_{T\in\mathcal L}(l_0^T,u_0^T)}
 \quad\bigcap_{T\in\mathcal L} \{\phi:\ (2),(3)\ \text{hold for }T\}.       \tag{4}
$$
Only integer $j$ are needed. This is a reformulation by positive witnesses. It gives no terminating negative test. This is a countable intersection of unions of explicitly given open convex conditions, relative to the admissible class.

Equivalently, number the lists by $n'=1,2,\ldots$. Let $s_{n'}$ be the minimum of all their strict slacks including $k-l_0,u_0-k$. Then $\sum_{n'\ge1}2^{-n'}\max(0,\min(1,s_{n'}))>0$ is the single-depth criterion. The truncation error after $N$ terms is at most $2^{-N}$.

## 3. Proof of Theorem 1

**Sufficiency.** Interpolate both boundaries linearly in $z$. Until any first contact with a boundary in cell $i$, $A\le b_i$ by monotonicity and the upper sum. Also $A\ge a_{i+1}$ even before the cell is complete. Indeed replace the density on each traversed cell $j$ by $g(l_{j+1})$, including the traversed part of the current cell. The resulting step profile decreases, so its weighted average can only decrease further on filling the remainder of the cell with the last value. This gives precisely the lower sum at its right endpoint.

Consequently the denominator stays positive and $\beta_i<F<\alpha_i$ by (2). The solution falls more slowly than the lower boundary and faster than the upper boundary. Both gaps increase while inside the band, excluding first contact, including at a node. Thus $y(r_n)<u_n<z_na_n\le m(r_n)/r_n$. If $y$ stayed positive forever, integration of $-y'(t)\ge m(r_n)/t^2$ would give $y(r_n)\ge m(r_n)/r_n$. This is impossible.

**Necessity.** Suppose there is a first zero $R$. Choose a rational $r_n<R$ sufficiently close to $R$ that $0<y(r_n)<m(r_n)/r_n$. On the compact interval $[0,z_n]$ all denominators are separated from zero and $-Y'$ has a positive minimum. For $\delta(z)=\epsilon e^{Lz}$ use the two curves $Y-\delta,Y+\delta$. At any $z$, the averages computed on either perturbed curve differ from the true one by at most $C\delta(z)$ since the average uses only earlier arguments. The corresponding $F$ values differ by at most $C'\delta(z)$ on a common regular compact set, with constants independent of $L$ provided $\sup\delta$ is small enough. Choose $L>C'+1$ first, then $\epsilon>0$ small. The curves are positive and strictly decreasing, the lower one's downward slope strictly exceeds the upper curve's $F$, and the upper one's downward slope is strictly less than the lower curve's $F$. The terminal inequality still holds using the upper height and lower average.

Sample on successively finer rational radius meshes including the chosen end. Secants converge uniformly to the respective derivatives on cells by uniform continuity. The mass sums converge uniformly to the corresponding averages even at arbitrarily small radii, since each normalized error is bounded by $4\pi/3$ times a density modulus of continuity at the largest cell width in $z$. Using opposite endpoints within each cell changes continuous factors by uniformly vanishing errors. All strict margins thus persist for a fine finite mesh. For that mesh perturb all heights slightly to rational values, preserving every strict inequality and containment of $k$. This proves necessity. Finally compactness of $[1/j,j]$ gives (4) in both directions.

## 4. The literal RVP conventions

For VP and EV take $k=\kappa$. With the RVP energy and raw $y_{\rm raw}=E_0-U$ as printed, use $k=\kappa-1$ if $\kappa>1$. The intervals then translate by one. For $0<\kappa\le1$ there is only vacuum, of zero mass and empty support. Thus (4) applies to every nonvacuum depth or to all raw depths if vacuum counts as finite. No profile gives a nonzero cluster for every raw $\kappa>0$.

If a first zero of $y_{\rm raw}$ itself is requested, it is a different event. For $\kappa>1$ it occurs exactly when $R$ is finite and $M/R>1$, by $y_{\rm raw}=1-M/R+M/r$ outside. Replace (3) by $u_n+1<z_n a_n$. Necessity again holds just inside $R$. For sufficiency this condition first implies finite radius. The vacuum limit gives $M/R=\int_{r_n}^\infty(-y'(t))\,dt-y(r_n)\ge m(r_n)/r_n-y(r_n)>1$. Equality $M/R=1$ would only give a zero at infinity. For raw $0<\kappa\le1$ the constant vacuum has no such zero.

## 5. Exactly what the cutoff alone can force

Fix the model, $k>0$, and the germ of an admissible profile, meaning its values on some unspecified sufficiently small right neighbourhood of zero. Two profiles represent the same germ when they agree throughout such a neighbourhood.

**Theorem 2.** Every representative gives a compact configuration at $k$ if and only if $J=\infty$. If $J<\infty$, both a compact configuration and a configuration of infinite radius with finite mass occur among the representatives at that same $k$.

### Divergent integral

For small $a>0$,
$$
 J<\infty\quad\Longleftrightarrow\quad\int_0^a g(v)v^{-4}\,dv<\infty.       \tag{5}
$$
Indeed $K_g(x)$ is comparable to $\sqrt{x}$ near zero. On interchanging the positive integrals the inner weight is comparable, for $0<t<a/2$, to
$$
 \int_t^a(v-t)^{1/2}v^{-4}\,dv
 =t^{-5/2}\int_1^{a/t}(w-1)^{1/2}w^{-4}\,dw\asymp t^{-5/2}.
$$
For EV use $\eta=1-e^{-t}$, a change of variable with derivative bounded above and below by positive constants there. No pointwise comparison of the two profile values is needed.

**Relation to the exterior problem.** S. Alarcón, J. García-Melián and A. Quaas, [Optimal Liouville theorems for supersolutions of elliptic equations with the Laplacian](https://doi.org/10.2422/2036-2145.201402_007), Ann. Sc. Norm. Super. Pisa Cl. Sci. (5) 16 (2016), 129–158, Theorem 1.1, p. 131. In dimension three their exponent $2(N-1)/(N-2)$ equals $4$. In either Poisson system an everywhere positive radial solution would give a positive exterior solution of $-\Delta y=4\pi g(y)$, hence a supersolution. The function $4\pi g$ is continuous and strictly positive on the positive half-line by §1. Thus [Alarcón, García-Melián and Quaas, Theorem 1.1, p. 131](https://journals.sns.it/index.php/annaliscienze/article/download/448/438#page=3) requires $\int_0^a g(v)v^{-4}\,dv<\infty$ for some $a>0$. By (5) this already excludes such a solution for $J=\infty$. Their work also treats existence on exterior domains when the integral converges. This alone does not match the exterior to a regular centre at a prescribed $k$ while preserving a prescribed cutoff germ.

The following direct estimate covers all three systems, including the nonlinear Einstein equations. The divergent implication for all three also appears in [Qingyun Qian’s revised proof for #7059](https://github.com/QingyunQian/OpenProblemHunter/blob/feeb457596e328e4c5714440285e1d0ab21ae273/problems/PC-002447-result/proof.md), under “A direct sufficient condition near the cutoff”. The matching construction below is the extra claim we ask to have reviewed.

For a solution positive at every radius let $x=m/r$. Then $0<x\le y$ by integration to infinity, $x\to0$, and $x'\ge-x/r$. Hence
$$
 \frac{m'}{m^3}=\frac{4\pi g(y)}{r x^3}
 \ge\frac{4\pi g(x)}{r x^3}\ge-4\pi g(x)\frac{x'}{x^4}.
$$
Integrate from any fixed positive radius to a large radius. The left integral is bounded by half the inverse squared initial mass. The right integral is a difference of primitive values, even if $x$ oscillates. Taking the limit gives (5) with finite integral. This proves the divergent case. For example a cutoff comparable to $\eta^{3/2}(\log(1/\eta))^{-p}$ forces compactness for $p\le1$.

### Why a finite integral does not decide a given profile

For the Newtonian profile $\phi(\eta)=\eta_+^\alpha$ with $3/2<\alpha<7/2$, $J$ converges. Nevertheless every positive depth gives finite radius. This check extends the power example $\alpha=5/2$ in [Qingyun Qian’s revised proof for #7059](https://github.com/QingyunQian/OpenProblemHunter/blob/feeb457596e328e4c5714440285e1d0ab21ae273/problems/PC-002447-result/proof.md) by the same Pohozaev identity. Put $p=\alpha+3/2\in(3,5)$. By scaling the density integral, $4\pi g(y)=C y^p$ for $y>0$ and $C>0$. If the solution stayed positive, monotonicity would imply $-y'=m/r^2\ge Cr y^p/3$. Hence $y=O(r^{-2/(p-1)})$ at infinity. Also $0\le -r y'=m/r\le y$. Differentiating and using the radial equation gives
$$
 \frac{d}{dr}\left[r^3\left(\frac{y'^2}{2}+\frac{C y^{p+1}}{p+1}\right)
                 +\frac12 r^2yy'\right]
 = C\left(\frac{3}{p+1}-\frac12\right)r^2 y^{p+1}>0 .
$$
The bracket vanishes at the regular centre. At infinity it is $O(r^{(p-5)/(p-1)})$ and also tends to zero, a contradiction. Compare the infinite-radius example at $\alpha=7/2$ in §6. The pair of continuations in Theorem 2 is stronger than a comparison of powers, since it keeps the entire germ fixed.

### A family of adjustable compact cores

Suppose now $J<\infty$ and choose one admissible representative $\phi_g$ of the germ. In the rest of the proof $g,P$ without subscripts denote its moments. To make a core, first use the auxiliary profile $b_0(v)=v_+$. By the divergent case its configuration of depth $d>0$ has finite radius $R_d$ and mass $M_d$. The crossing is transverse. Both quantities depend continuously on $d$ by (1), including the regular vacuum continuation through the crossing. Put $D_d=D_\sigma(M_d,R_d)$. Since $m(r)/r^3\ge M_d/R_d^3$ in the core,
$$
 d\ge\int_0^{R_d}m(r)r^{-2}\,dr\ge M_d/(2R_d).
$$
Thus $D_d\to0$ as $d\downarrow0$. Choose $0<d_1<d_2<k$ with $k-d-D_d$ positive at $d_1$ and negative at $d_2$, using $D_k>0$.

Replace $b_0$ by $b(v)=v_+^3/(v^2+\delta^2)$ with $\delta>0$ small. It is $C^2$ across zero. Although its germ has changed, **all** crossings for $d\in[d_1,d_2]$ persist. Indeed $b\to b_0$ uniformly on compact sets, so the moment functions converge in $C^1$ there by differentiation of the kernels. Continuous dependence and transversality give persistence in a neighbourhood of each $(d,0)$, then use a finite cover. Take $\delta$ small enough also to preserve the strict endpoint signs. Keep $R_d,M_d,D_d$ for these smoothed cores.

Write $s=k-d$. Use the shifted profile
$$
 B_s(\eta)=
 \begin{cases}
 b(\eta-s),&\text{VP or RVP},\\
 b(1-e^s(1-\eta)),&\text{EV}.
 \end{cases}
$$
It vanishes near zero. Its moments at $y$ equal those of $b$ at $y-s$, directly by translating $h$ in the convolution. Thus at depth $k$ it produces the core of depth $d$ with potential increased by $s$. At $r\ge R_d$ this gives
$$
 m=M_d,\qquad y=s-D_d+D_\sigma(M_d,r).                              \tag{6}
$$
These intermediate cores can have a vacuum at positive $y$ because their profiles have a gap. The final profiles below are positive throughout.

### A finite-mass exterior for a small background

Add $\varepsilon\phi_g$ to $B_s$. Choose $0<a_*<\min M_d$ and $m_+>\max M_d$ over the compact parameter interval. Set $A_*=8m_+$. Fix a common matching radius $B$ greater than all $R_d$ and $8m_+$ with $A_*/B<k-d_2$, and so large that (6) at $d_2$ is negative at $B$. On $[0,B]$ continuous dependence, uniformly for the compact parameter interval, keeps the interior regular for sufficiently small $\varepsilon$. Its values at $B$ are continuous in $(d,\varepsilon)$ and its mass $b_B$ there belongs to $[a_*,m_+]$. For $d=d_2$ the perturbed potential at $B$ is still negative. This supplies the compact example.

We now solve the exterior with prescribed $m(B)=b_B$ and $y(\infty)=0$. Use the closed set of continuous functions on $[B,\infty)$ with norm $\|y\|_*=\sup r|y(r)|$ satisfying
$$
 a_*/r\le y(r)\le A_*/r,\qquad
 y(r)-y(t)\ge a_*(1/r-1/t)\quad(t\ge r).
$$
This complete set is nonempty, convex and lies below the activation threshold $s$. For a trial $y$ put
$$
 m_y(r)=b_B+4\pi\varepsilon\int_B^r t^2 g(y(t))\,dt,\qquad
 (Ty)(r)=\int_r^\infty\frac{m_y(t)/t^2+4\pi\varepsilon t P(y(t))}{1-2\sigma m_y(t)/t}\,dt .       \tag{7}
$$
By (5), $I=\int_B^\infty t^2g(A_*/t)\,dt=A_*^3\int_0^{A_*/B}g(v)v^{-4}\,dv<\infty$. For $4\pi\varepsilon I\le m_+$ one has $a_*\le m_y\le2m_+$, with denominator at least $1/2$. Since $r\int_r^\infty tP(y(t))dt\le I$, the upper norm bound for $Ty$ is $2(2m_++m_+)<A_*$. Its lower and difference bounds follow from the integrand being at least $a_*/t^2$.

For $G=g$ or $P$, the following estimate avoids any uniform power bound on the derivative of the microscopic input. Put $v_*=A_*/B$. By integration by parts from a positive lower endpoint and dropping the nonpositive lower boundary term,
$$
 \int_0^{v_*}G'(v)v^{-3}\,dv
 \le G(v_*)v_*^{-3}+3\int_0^{v_*}G(v)v^{-4}\,dv <\infty .
$$
For any convex combination $y_\theta$ of two trial functions the inverse $t=t(v)$ is locally Lipschitz on the positive range and $|dt/dv|\le t^2/a_*$ almost everywhere, by the difference bound. Also $t(v)\le A_*/v$. Thus
$$
 \int_B^\infty t^2|G(y_1)-G(y_2)|\,dt
 \le\|y_1-y_2\|_*\sup_\theta\int_B^\infty tG'(y_\theta(t))\,dt
 \le\|y_1-y_2\|_*\,\frac{A_*^3}{a_*}\int_0^{v_*}G'(v)v^{-3}\,dv .             \tag{8}
$$
Indeed on finite intervals the change of variable applies to the absolutely continuous inverse. Then take increasing intervals. The first inequality follows by integrating along the segment between the trial values.

In particular the mass difference is bounded uniformly by $C\varepsilon\|y_1-y_2\|_*$ for the same $b_B$. In (7) the difference of reciprocal denominators is at most $8|m_1-m_2|/t$. The integral of the numerator multiplied by $r$ is bounded by $2m_++4\pi\varepsilon I$. For the difference of the two pressure numerators use $rt\le t^2$ and (8). These estimates give a contraction constant $C'\varepsilon$, uniform in $b_B$. The fixed point varies continuously in the boundary mass and $\varepsilon$ by the uniform contraction estimate. At $\varepsilon=0$ it equals $D_\sigma(b_B,r)$. The fixed point solves the exterior equations and has finite limiting mass by the bound on $I$.

### Matching and restoring the exact germ

Subtract the exterior fixed point's value at $B$ from the interior potential there, using the interior mass as boundary mass. At $\varepsilon=0$ the difference is $k-d-D_d$ by (6). For sufficiently small positive $\varepsilon$ the opposite endpoint signs persist. Continuity gives a matching $d$. The values of both fields agree at $B$ and the exterior is everywhere below $s$, so the core term vanishes there. Uniqueness gives the global solution for $B_s+\varepsilon\phi_g$. It has positive potential at every finite radius and finite mass. In EV the lapse tends to one with $E_0=1$ for this infinite tail, as allowed by the stated construction.

For each of the two examples multiply the whole profile by $1/\varepsilon$. This exactly restores the prescribed germ, since $B_s$ vanishes in a neighbourhood of zero. The new fields are $y(r/\sqrt\varepsilon)$ and $\sqrt\varepsilon\,m(r/\sqrt\varepsilon)$, by substitution. The depth and finiteness properties are unchanged. The two profiles are admissible and can be taken to coincide with the given germ on a common neighbourhood. This proves Theorem 2.

## 6. Concrete checks of the finite tests

Use $K=10^{-5}$, $k=K$, and $\phi(\eta)=3\sqrt{2}\sqrt{\eta_+}/(4\pi^3 K)$. For $0<x\le2$ put $D(x)=(4\pi/3)g(Kx)/K$. The VP integral gives $D(x)=x^2$ by $\int_0^1\sqrt{u(1-u)}\,du=\pi/8$. In all three models
$$
 (1-K)x^2\le D(x)\le(1+10K)x^2,\qquad
 4\pi P(Kx)/K\le4K D(x).
$$
Indeed $(1-e^{-t})/t\ge e^{-t}$, the EV density kernel ratio to $\sqrt{2t}$ is between 1 and $e^{4t}$, and the RVP ratio $(1+t)\sqrt{1+t/2}$ satisfies the same bounds. Here $e^{8K}\le(1-8K)^{-1}<1+10K$. The EV pressure-to-density ratio is at most $(1-e^{-2Kx})/3\le4K/3$.

[check.py](check.py) generates rational bands using these envelopes and verifies stricter versions of (2)–(3) with heights in units of $K$. On the mesh of step $1/8$, eleven cells suffice simultaneously for all three models. In contrast, for the VP profile proportional to $\eta_+^{7/2}$ normalized to $g(y)=3y^5/(4\pi)$ at $y>0$, the exact solution of depth one is $y=(1+r^2)^{-1/2}$, $m=r^3/(1+r^2)^{3/2}$. Its mass tends to one with infinite radius. Its escape ratio $(m/r)/y=r^2/(1+r^2)$ stays below one. No passing band exists for it by Theorem 1. Failure of a particular finite mesh alone would never establish that conclusion.

# The growing-order Landau limit by velocity traces and finite comparison fields

Denis Titov · [PC-11492](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11492)

## 1. Statement and normalization

**Theorem.** Keep (H1)–(H4) of [Duerinckx and Le Bihan, arXiv:2511.10778v1](https://arxiv.org/abs/2511.10778), with smooth compactly supported real pair potential, Maxwellian $M$ of inverse temperature $\beta>0$, fixed $\kappa>0$, and initial datum $G\in C_c^\infty$. For every fixed $d\ge2$ and every finite top $J=J(N)\to\infty$, including $J=N$, the tagged component at time $N\tau$ converges strongly in $L^\infty([0,T];L^2(M\,dv))$ on every finite interval to (1.18) of that paper. We use the Landau tensor in its Fourier form (1.20) with dielectric function one. Its isotropic reduction (1.19) is for radial potentials.

This proves the growing finite hierarchy alternative in the question. No construction at infinite top for fixed $N$, limit at $\kappa=0$, or conclusion for the microscopic dynamics is required or claimed.

Set $h=N^{-1/3}$, $\rho=\sqrt M$, and use macroscopic time throughout. Transform in space, conjugate each velocity by $\rho$, and multiply the order-$m$ correlation by $N^{m/2}$. Use sector measure
$$
 d\mu_m=\frac1{m!}\prod_{j=1}^m d_*k_j\prod_{j=0}^m dv_j,\qquad
 d_*q=(2\pi)^{-d}dq,\qquad k_0=-\sum_{j=1}^m k_j.
$$
Thus the factorial in [equations (2.3)–(2.7)](https://arxiv.org/pdf/2511.10778#page=9) is carried by the measure. Write $K=(k_0,\ldots,k_m)$ and $v=(v_0,\ldots,v_m)$. The unknowns are symmetric in the bath labels. We work in the full sector $L^2$ realization of (2.3). No estimate below requires evaluating an arbitrary sector field on a lower-dimensional wave slice. We write $\nabla$ for all velocity gradients in the sector. Use
$$
 P_m=\partial_\tau+iK\cdot v/h^3-\kappa\Delta_v,\qquad
 P_m u_m=h^{-3/2}\big[C_m u_{m-1}+\operatorname{div} Q_{m+1}u_{m+1}\big].        \tag{1}
$$
Suppress absent neighbours. Initially only $u_0=\rho G$ is nonzero. The following split notation specifies all the maps. Given a parent $j$ in the lower sector and a new bath label $l$, split its wave $p_j$ into $k_j=p_j-q$, $k_l=q$. All other old waves are unchanged. The inverse merge adds $k_l$ to $k_j$ and deletes $l$. Both have unit Jacobian with $q$ included. Use $b(q)=-iq\widehat V(-q)$, with Fourier kernel $e^{-ik\cdot x}$. Then
$$
 C_m f=\sum_{l=1}^m\sum_{j\ne l}\rho(v_l)b(k_l)\cdot\nabla_j f(\text{merged at }j,l).
$$
The $j$-component of $Q_m z$ is the integral of $\overline{b(q)}\rho(w) z$ over $d_*q\,dw$ after splitting at $j$ with $l=m$ and $v_l=w$. Symmetry cancels the factor $m$ from the choices of label against the factorial. Thus $\operatorname{div} Q_m=-C_m^*$.

The diffusion matrix used below is
$$
 A(v)=\int d_*q\,\overline b(q)\otimes b(q)
 \int_0^\infty e^{it q\cdot v}\widehat M(tq)\,dt
 =\pi\int d_*q\,q\otimes q\,|\widehat V(q)|^2
          \int M(w)\delta(q\cdot(v-w))\,dw .                    \tag{2}
$$
Indeed the tensor is real and even in $q$, so one may halve the full time integral. The time integral in absolute value is bounded by $C/|q|$, also after any fixed number of $v$ derivatives with a derivative-dependent constant. In particular $A$ is nonnegative, smooth and bounded with all derivatives. For a radial potential, integrating on the orthogonal hyperplane gives the factor $\omega_{d-1}/(d\omega_d)$ multiplying $\pi\int |q||\widehat V(q)|^2d_*q$ in (1.19), with $\omega_j$ unit ball volume. For a general potential the hyperplane integral retains directional dependence. On a sector let $A_m$ be block diagonal with blocks $A(v_j)$ and $D_m=\kappa I+A_m$. Reserve $f_0$ for the solution of
$$
 \partial_\tau f_0=\operatorname{div}(D_0\nabla f_0),\qquad f_0(0)=\rho G.
$$
It has bounded Schwartz seminorms on finite time intervals, including time derivatives. For example, differentiate the equation and take polynomially weighted energy estimates. Commutators from differentiated coefficients have one exterior divergence and at most the current order of derivatives inside. Derivatives of polynomial weights cost a lower weight. Absorb the top gradient by ellipticity and use Gronwall, first with bounded regularizations of the weights. Sobolev embedding gives the stated bounds. Undoing the conjugation gives exactly the differential operator in (1.18).

## 2. A bound on all birth traces

Norms are on $[0,T]$ in $L^2(d\tau\,d\mu_m)$ unless a time or a supremum is specified. In a dual norm $H^{-1}_v$ we integrate the other variables in $L^2$. Constants can depend on $T,\kappa,M,V$. Write $d_m(z)=\|\nabla z_m\|$. For $m\ge1$ set
$$
 t_m(z)^2=h^{-3}\int\frac1m\sum_{l=1}^m
       |k_l|\langle\widehat k_l\cdot\eta_l\rangle^{-2}
       |\mathcal F_v z_m|^2,\qquad \widehat k_l=k_l/|k_l|.        \tag{3}
$$
Here $\mathcal F_v$ is unitary, $\eta$ is dual to $v$, and the integral includes time and replaces $v$ by $\eta$ in the sector measure. A zero wave contributes zero. Set $t_0=0$.

A source $S_m$ of the form $\sum_l \rho(v_l)F_l(K,v_{\ne l})$ has the estimate
$$
 |h^{-3/2}\langle S_m,z_m\rangle|\le B_m(S)t_m(z),\qquad
 B_m(S)=C_\rho\sqrt m
    \left(\sum_l\int |k_l|^{-1}|F_l|^2\right)^{1/2}.            \tag{4}
$$
The last measure omits $dv_l$. Use Cauchy–Schwarz after transforming in $v_l$ and $\|\langle\eta_l\rangle\widehat\rho\|_2<\infty$. The estimate holds on any subinterval with right side bounded by the full norms. In particular $B_m(C_m z_{m-1})\le C m d_{m-1}(z)$, by the factorial, Cauchy–Schwarz over parents and $\int |b(q)|^2/|q|\,d_*q<\infty$. These pairings also hold with a bounded velocity Fourier multiplier on the test.

We claim, **uniformly in $h,J$**,
$$
 \sup_\tau\sum_{m=0}^J\|u_m(\tau)\|^2
 +\sum_{m=0}^J d_m(u)^2
 +\sum_{m=1}^J (1+m)^{-4}t_m(u)^2\le C.                     \tag{5}
$$
Energy gives the first two bounds by exact cancellation. For the third test (1) against the self-adjoint Fourier multiplier
$$
 R_m=\frac1m\sum_{l=1}^m \arctan(\widehat k_l\cdot\eta_l).
$$
It commutes with gradients and has bounded norm. The real transport pairing gives $t_m^2/2$ by integration by parts in $\eta$ since transport is $-h^{-3}K\cdot\partial_\eta$. The endpoint and diffusion terms cost at most $C(\|u_m(0)\|^2+\|u_m(T)\|^2+d_m^2)$. The two interactions cost
$$
 C m d_{m-1}t_m+C(m+1)d_m t_{m+1}.
$$
For the second use adjointness and $\|\nabla R_m u_m\|\le (\pi/2)d_m$. Sum with weights $(1+m)^{-4}$ and absorb using Cauchy–Schwarz, since neighbouring weights are comparable and $m^2(1+m)^{-4}$ is bounded. Explicitly, for $w_m=(1+m)^{-4}$ the two squared factors are $m^2w_m\le1$ and $(m+1)^2w_m^2/w_{m+1}=(m+2)^4/(m+1)^6\le81/64$ for $m\ge1$. This proves (5).

For precision about energy solutions, at each finite $J,h$ all the interaction terms without the scaling are bounded from the velocity $H^1$ sum to the $L^2$ sum by the split formula, with a finite $J$-dependent constant. The free semigroup in velocity Fourier variables translates by $K\tau/h^3$ with damping $\exp(-\kappa\int_0^\tau|\eta+Ks/h^3|^2ds)$. It is contractive and has velocity gradient bound $C(\kappa\tau)^{-1/2}$ by completing the square. Duhamel iteration in the short-time norm $\sup\|u\|+\sup\sqrt\tau\|\nabla u\|$ is contractive for sufficiently small time with $J,h$ fixed, and iteration extends it. For given integrable $L^2$ forcing the free energy identity follows by approximation along these characteristics, controlling the integral of the squared gradients by the endpoint bound and forcing. This justifies the energy test also for the coupled solution. For the multiplier identity first bound $K$ by truncating the integration region in the free forced identity, then remove this cutoff by monotonicity of the positive term and convergence of the other pairings. At fixed $J,h$ the forcing is integrable even before (4) is used. The argument requires no uniform bound on the norm of the full interaction operator.


## 3. Oscillatory integral estimate

Suppose $U$ is an $n\times m$ matrix of full column rank depending smoothly on wave parameters on a compact set where rank stays full. For smooth $a(s,v)$ on $s\in[0,\infty)^m$ with rapid decay in $s,v$, set
$$
 \mathcal I_h(a)=h^{-m/2}\int_{s\ge0}e^{-iv\cdot Us/h}a(s,v)\,ds .
$$
Other parameters are spectators, with uniform bounds on compact sets. Then
$$
 \lim_{h\to0}\|\mathcal I_h(a)\|_{L^2_v}^2
 =\frac{(2\pi)^m}{\sqrt{\det(U^tU)}}
       \int_{s\ge0}\int_{U^tv=0}|a(s,v)|^2\,d\mathcal H^{n-m}(v)\,ds.       \tag{6}
$$
This holds also for amplitudes converging in these seminorms. Expand the square, set $s'=s+hz$, and integrate first in $v$. Repeated integration by parts bounds the integral by $C_R\langle s\rangle^{-R}\langle z\rangle^{-R}$ for arbitrarily large $R$. The domain constraint on $s'$ disappears for almost every $s$. Dominated convergence and Fourier inversion yield (6). The argument gives uniform bounds also for time-slice norms and after integration in spectators. We may include an extra parameter $q$ with weight $|b(q)|^2/|q|$ when the matrix is independent of $q$ and the amplitudes have uniformly bounded seminorms for a fixed cutoff after factoring out $b$.

For $m\ge1$, $\mathcal I_h(a)\to0$ in $L^2_{\tau,K}H^{-1}_v$. First cut away $|Us|\le\epsilon$ smoothly. On the rest one integration by parts in $v$ writes the integral as $h$ times the divergence of bounded packets plus $h$ times bounded packets by (6). The discarded part has arbitrarily small limiting norm by (6) since $Us=0$ only at $s=0$.

## 4. Finite comparison fields

Fix an integer $M_0\ge1$ independently of $h$, and take $J>M_0$. Construct symmetric $f_m$ for $1\le m\le M_0$, setting higher components to zero in the comparison only. At each step the previous localizations are held fixed. First take a limsup as $h\downarrow0$, then remove the **new** localization. Section 7 gives the finite choice of parameters.

A history chooses the order in which the $m$ distinct bath labels are added and the parent at each birth. Merging the final waves in reverse determines all previous waves and transfers. Let $K^p$ denote the waves just after birth $p$, padded by zeros for absent particles. Then $K^p-K^{p-1}$ has transfer $q_p$ at the child and $-q_p$ at the parent, with $K^0=0$. The columns of $U=(K^1,\ldots,K^m)$ are independent whenever all transfers are nonzero, by triangularity of the differences at the new labels. The $s_p$ are successive time gaps in units of $h^2$ in macroscopic time. Write $\Xi=Us$. Each history gives one field $h\mathcal I_h(a)$. Sum all of them without a factorial.

At a new order $m$, take old ages $s'$, frequency $\xi=\sum_{p<m} K^p s_p$ and amplitude $a_{\rm old}$. Append label $l$ at parent $j$ with wave $q$ and velocity $w$. Define
$$
 Z_j=\begin{cases}
 \nabla_j f_0 & m=1,\\
 (h\nabla_j-i\xi_j)a_{\rm old} & m>1.
 \end{cases}
$$
The gradient of the old field is the normalized old integral of $Z_j$. Put $K=K^m$, $s=s_m$ and
$$
 a=\rho(w)\,\chi\, b(q)\cdot Z_j\
 \exp\left[-\int_0^s(\xi+rK)^t D_m(v)(\xi+rK)\,dr\right].           \tag{7}
$$
Use the same localization rule on all relabellings. The smooth multiplier $0\le\chi\le1$ may depend on old waves, velocities, ages, new transfer and parent. It is independent of $w,s,h,\tau$. All transfers lie in compact annuli for fixed localizations. Amplitudes are uniformly Schwartz in velocities and ages on their half-spaces, converge with these bounds as $h\to0$ and have the same properties under fixed finite differentiations in the parameters. Indeed the new child's component of the damping gives at least $\kappa |q|^2s^3/3$, and the previous ages are localized at each new step. Thus (6) gives
$$
 \sup_\tau\|f_m(\tau)\|=O(h),\qquad d_m(f)=O(1) \quad(m\ge1)      \tag{8}
$$
for fixed choices. No bounds on these implicit constants as $m$ increases are used.

### Localizations and negligible sets

For the first birth cut $q$ to an expanding compact annulus. At later births take smooth compact exhaustions in old ages (strictly positive), old velocities and $q\ne0$. Impose the following open conditions, staying a positive distance from their failures on each compact support.

* Every old frequency $\xi_i$ is nonzero. The shifted wave $k_j=p_j-q$ of the parent is linearly independent of $\xi_j$. Here $p_j$ denotes its wave just before the split.
* For every other old label $i\ne j$ the vector
$$
 Y_{ji}=\sum_{p<m}s_p(v_{\pi_p(j)}-v_{\pi_p(i)})                \tag{9}
$$
is nonzero. The map $\pi_p$ follows the parent chain back to the label present at step $p$, fixing any label already present.

The localization tends to one on this good set. For example take products of smooth scalar cutoffs on squared norms, the squared exterior product and ages. No restriction on the new velocity is made. Two properties will be useful.

First, along the last interval **all old labels** have $|\xi_i+s k_i|$ bounded below by a positive constant on fixed localized histories, uniformly for $s\ge0$. For the splitting parent this is transversality and compactness. An unchanged label follows the same ray since birth or last split. At birth it starts along its nonzero wave, and at a later split the positive-distance property is imposed afresh. The tag starts with the first split along the opposite nonzero wave. Old time gaps on the new support are strictly positive. This proves the assertion inductively. In particular old frequencies are nonzero for positive earlier gaps on contributing histories.

Second, the exclusions have measure zero for the **limiting old norm measure in (6)**, with integration in $q$. For fixed old data the forbidden new waves lie in a line, null for $d\ge2$. The plane of old velocities is given by $q_p\cdot(v_{\rm child}-v_{\rm parent})=0$ for each old birth, by differencing columns. Use the tag velocity and independent transverse relative velocities along the edges as coordinates on that plane. For (9), vary the transverse increment on the birth edge of the younger of $i,j$. It affects its ancestral velocity from its birth onward and cannot affect the older label's chain. Its coefficient is up to sign the sum of positive gaps from that birth to the present. The transverse space has dimension $d-1\ge1$, so $Y_{ji}=0$ is a proper null subspace. This verifies the exclusion on the actual resonant measure at each finite order.

### Bulk equation

Let $S_m$ be the sum of boundary sources obtained from $C_m f_{m-1}$ by inserting $\chi$ inside each history integral. Each summand is the normalized old integral of $\rho(w)\chi\, b(q)\cdot Z_j$. It is of type (4). We have
$$
 \lim_{\text{new cutoff removed}}\limsup_{h\to0}
       B_m(S_m-C_m f_{m-1})=0.                                  \tag{10}
$$
Use the triangle inequality on finitely many old histories and parents, then (6) in old variables with $q$ as spectator after the split change of variables. The limiting integral has factor $|1-\chi|^2$, and is dominated by the integrable old norm density times $|b(q)|^2/|q|$. The second property above gives (10). For $m=1$ this is ordinary dominated convergence.

For every fixed localization,
$$
 (\partial_\tau+iK\cdot v/h^3-\operatorname{div}D_m\nabla) f_m
       =h^{-3/2} S_m+r_m,\qquad
 \|r_m\|_{L^2_{\tau,K}H^{-1}_v}=o(1).                            \tag{11}
$$
In each packet the transport on the exponential is $-h^{-2}\partial_s$ of that exponential. Integrate by parts in $s$. The boundary coefficient is $h^{1-m/2}h^{-2}=h^{-3/2}h^{-(m-1)/2}$. The derivative of (7) cancels the principal diffusion term exactly. Terms with one derivative on the velocity exponential are normalized packets of size $O(1)$ in $L^2$ and go to zero in $H^{-1}_v$ by §3. Terms with no such derivative, including the time derivative, have a further factor $h$. This proves (11).


## 5. Flux identification

With earlier choices fixed we have
$$
 \lim_{\text{new cutoff removed}}\limsup_{h\to0}
      \|h^{-3/2}Q_m f_m-A_{m-1}\nabla f_{m-1}\|=0.              \tag{12}
$$
Keep the output waves fixed and apply the $i$-component of $Q_m$, removing label $m$. There are three cases.

**An older label is removed.** On such a history the derivative of the total phase with respect to its velocity is its final frequency, separated from zero by §4. The removed wave is integrated on bounded support and all output waves are bounded at fixed cutoff. Integrating by parts arbitrarily many times in the removed velocity gains arbitrary powers of $h$, against the prefactor $h^{-(m+1)/2}$. The remaining variables have rapid velocity decay and integrable age bounds. Thus this contribution tends to zero in the stated norm.

**The newest label is removed at its own parent $i=j$.** The old waves are precisely the fixed output waves. Change $s=ht$. After the outside scaling the prefactor is now $h^{-(m-1)/2}$. The phase of the old packet is unchanged, and the remaining time phase is
$$
 e^{-it P\cdot v_{\rm old}}\ e^{-itq\cdot(w-v_j)},\qquad P=K^{m-1}\text{ on old labels}.
$$
In the normalized old integral replace $Z_j$ by
$$
 \int d_*q\,\chi\,\overline b(q)\otimes b(q)
 \int_0^\infty\!\!\int M(w)
 e^{-it P\cdot v_{\rm old}-it q\cdot(w-v_j)}
 e^{-\int_0^{ht}(\xi+rK)^tD_m(\xi+rK)\,dr}\,dw\,dt\ Z_j.           \tag{13}
$$
The $w$ integral gives arbitrarily fast decay in $t$ by integration by parts along $q$, since the transfer stays away from zero. This holds with derivatives in the remaining variables. Indeed derivatives of the damping have at most polynomial growth in $ht$, uniformly controlled by its cubic decay on the support. Each derivative of the time phase costs at most a fixed polynomial in $t$ and velocities, which the integration by parts and Schwartz bounds cover. For $m=1$ the same proof uses the decay of $Z_0$ in the old velocity. Consequently (13) converges in the amplitude seminorms at fixed cutoffs by setting $h=0$.

On the old norm plane, $P\cdot v_{\rm old}=0$ by the last column of the old matrix (for $m=1$, $P=0$). The time integral after removal of $\chi$ thus gives (2). To justify removing $\chi$, apply (6) at fixed localization to the difference with $A(v_j) Z_j$. On its plane the limiting difference is bounded in norm by
$$
 C |Z_j| \int |1-\chi|\, |b(q)|^2 |q|^{-1}\,d_*q ,
$$
which tends to zero almost everywhere with an integrable square majorant by §4. This proves the direct contribution in (12). There is exactly one such extension for each old history and each specified output component.

**The newest label is removed at a different parent $i\ne j$.** With output waves $P'$ fixed, the prebirth waves of the actual history are $P=P'+q(\mathbf e_j-\mathbf e_i)$ in label notation. Under earlier merges the two signed increments move to their respective ancestors. Thus the $q$ derivative of the old phase $v\cdot\xi$ is exactly (9), independent of $q$. After $s=ht$, integrate first in $w$ as above. All $q$ derivatives of the remaining amplitude are rapidly decreasing in $t$ at fixed localization. The old phase has derivative bounded away from zero on this support. Integration by parts in $q$ gains arbitrarily many powers of $h$ and beats $h^{-(m-1)/2}$, with old ages and waves confined to compact sets. This proves (12) in all cases.

## 6. Cost of each extra level

Use the abbreviations
$$
 E_m=\int\nabla f_m^* D_m\nabla f_m,\qquad
 H_m=\int\nabla f_m^* A_m\nabla f_m,\qquad
 H_m\le\gamma E_m,\quad
 \gamma=\frac{\|A\|_\infty}{\kappa+\|A\|_\infty}<1 ,
$$
using the matrix operator norm. A crucial point is that $\gamma$ is independent of the order. We show that $E_m=H_{m-1}$ up to an arbitrarily small absolute error in limsup for each newly chosen level. This bypasses any count of interference terms between histories.

First, at fixed old choices, $\limsup_{h\to0} t_m(f)$ stays bounded as the new localization is removed. Test (11) with $f_m$ and then $R_m f_m$. Endpoint norms are $O(h)$ by (8). The pairing of $r_m$ in either test is $o(1)$ by (8) and (11) for each fixed cutoff. Boundedness of $D_m$ and commutation of $R_m$ with gradients suffice in the second test. Thus
$$
 E_m\le B_m(S_m)t_m(f)+o(1),\qquad
 t_m(f)^2/2\le C E_m+B_m(S_m)t_m(f)+o(1).
$$
The constant $C$ is independent of the cutoff. The limsup of the source bound stays finite by (10) and (4). The two inequalities give the asserted trace bound, and also a bound on $\limsup E_m$ independent of the new localization.

Now test (11) with $f_m$ retaining the sign of the source. Replacing $S_m$ by $C_m f_{m-1}$ costs at most $B_m(S_m-C_m f_{m-1})t_m(f)$, negligible in the two limits. Adjointness makes the resulting pairing exactly
$$
 \operatorname{Re}\langle \nabla f_{m-1}, h^{-3/2}Q_m f_m\rangle .
$$
By (12) and boundedness of the previous gradient this approaches $H_{m-1}$ in the same sense. We have proved
$$
 \lim_{\text{new cutoff removed}}\limsup_{h\to0}|E_m-H_{m-1}|=0.   \tag{14}
$$

## 7. Comparison at arbitrary actual top

Fix $M_0$ and $\varepsilon>0$. Successively choose the localizations $1,\ldots,M_0$ so that each of (10), (12), (14) has limsup at most $\varepsilon$ before removing that localization. Earlier estimates involve only earlier fields. Hence
$$
 \limsup E_{M_0}\le\gamma^{M_0} E_0+\frac{\varepsilon}{1-\gamma},
 \qquad
 \limsup\sum_{m=0}^{M_0} E_m\le\frac{E_0+M_0\varepsilon}{1-\gamma}.      \tag{15}
$$
Take $\varepsilon\le1/M_0$. Put $z=u-f$. Its equation has the same skew pair of couplings as (1). Its initial squared norm is $O(h^2)$ by (8) at fixed choices. Its summed gradient norm stays bounded in limsup by (5), (15). For use as tests in the finitely many source errors, $t_m(z)$ for $1\le m\le M_0$ have limsups bounded by a polynomial in $m$ with constants independent of small $\varepsilon$. Indeed (5) gives this for $u$ and §6 gives it for $f$ since $\limsup B_m(S_m)\le Cm\limsup d_{m-1}(f)+\varepsilon$. Also $t_{M_0+1}(z)=t_{M_0+1}(u)\le C(M_0+2)^2$.

Test the difference equation by $z$ up to any time $\tau\le T$ and sum all orders. The couplings of $z$ cancel. Equations (1), (11) give the following complete list of errors, with signs immaterial for the bounds.

* The $r_m$ terms are $o(1)$ for fixed choices by their dual bounds and the energy bounds on $z$. Level zero has no bulk error.
* At orders $1,\ldots,M_0$ the source mismatches in (10) cost at most $\sum B_m(S_m-C_m f_{m-1})t_m(z)$. At orders $0,\ldots,M_0-1$ the flux mismatches in (12) pair with $\nabla z_m$. Together these have limsup at most $C_{M_0}\varepsilon$.
* At order $M_0$ the unmatched flux $A_{M_0}\nabla f_{M_0}$ costs at most $\|A\|_\infty d_{M_0}(f)d_{M_0}(z)$. At order $M_0+1$ the entire unbalanced source costs at most $C(M_0+1)d_{M_0}(f)t_{M_0+1}(u)$ by (4). Above that there is no comparison field and no residual.

The estimates are uniform in the stopping time. Therefore
$$
 \limsup_{N\to\infty}\sup_{\tau\le T}\|u_0(\tau)-f_0(\tau)\|^2
 \le C_{M_0}\varepsilon+
 C(M_0+2)^3\left(\gamma^{M_0}E_0+\frac{\varepsilon}{1-\gamma}\right)^{1/2}.
$$
The left side contains no localization or comparison depth. First send $\varepsilon$ to zero at fixed depth, then send $M_0$ to infinity. This proves the theorem. In particular no large-order control of a stationary-phase constant, no uniform transversality angle and no exchange of cutoff and particle limits are needed.

### The convention for the tensor

If (1.19) is read literally as a rotation-invariant formula even for nonradial potentials, that extension is false. For example take $V=-\partial_1^2 W$ for a nonzero real smooth compactly supported radial $W$ (one may use a radial autocorrelation). At $v=0$, (2) has diagonal ratio $A_{11}/A_{22}=5$ by the spherical moments of $q_1^6$ and $q_1^4 q_2^2$, obtained also by dividing the corresponding Gaussian moments. The isotropic expression has ratio one. Taking $f_0(0,v)$ equal to $v_1^2-v_2^2$ near zero with a smooth compact cutoff separates the two generators at the origin, hence the two evolutions. The result for radial potentials uses exactly (1.19), with no ambiguity.

### Scope and related work

The starting hierarchy and the target are those of [Duerinckx and Le Bihan, §§1.3–2.2](https://arxiv.org/abs/2511.10778). Their Theorem 1.3 gives quantitative rates at fixed truncation under dimension and diffusion assumptions. The proof here uses positive velocity diffusion twice, in the exact trace estimate and in (15). It gives qualitative convergence for growing finite tops. [Bodineau and Le Bris](https://arxiv.org/abs/2602.16440) treat a tagged particle interacting with a free gas. Here old bath labels can themselves give birth. [Issue 7814](https://github.com/OpenRSI-Foundation/physics-commons/issues/7814) concerns the separate fixed-order zero-diffusion question PC-11491. No result at zero diffusion is used.


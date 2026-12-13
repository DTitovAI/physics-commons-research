# Positive equilibrium transport and bounds on the diffusive response of a pinned quartic chain with velocity flips

Denis Titov · Independent researcher · [PC-2945](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2945)

## Statement and scope

Take the periodic chain of the question, with $m=\omega_0>0$, $V(r)=r^2/2+\beta r^4/4$, $\beta>0$, and independent Poisson velocity reversals of rate $\gamma>0$ per site. No exchange noise is added. Use equilibrium at temperature $T>0$, with Boltzmann constant one. In all thermodynamic limits the parameters are fixed.

* The per-site Abel Green–Kubo conductivity exists in the order volume first, then frequency down to zero. It is strictly positive and finite. The equilibrium variance of the time integral of the total current, divided by the volume, has an asymptotic linear slope in this same order of limits.
* At nonzero wave numbers tending to zero, the normalized linear energy response to a local equilibrium perturbation satisfies two explicit heat resolvent bounds on the diffusive time scale. The bounds use the **same two positive finite constants** that bracket the Green–Kubo diffusivity candidate.
* For fixed pinning and flip rate, the common interval can be made of width $O((\beta T)^2)$ as $\beta T\downarrow0$. Its upper endpoint uses only static averages. At $\beta=0$ it collapses to the harmonic value.

This does not identify the response as a single heat kernel for fixed $\beta>0$. In particular the question's nonlinear law of large numbers from a fixed nonconstant temperature profile is left open.

A separate [unpinned application](unpinned.md) proves positivity for smooth uniformly convex springs and a low-temperature expansion for even springs, using only flips. It works with product stretches, which require a different equilibrium measure from the pinned problem.

## 1. Notation

Let $U$ be the total potential, $r_i=q_{i+1}-q_i$, $U_i=\partial_{q_i}U$, and $K_i=V''(r_i)=1+3\beta r_i^2$. With indices modulo $N$ define
$$
 e_i=p_i^2/2+m^2 q_i^2/2+[V(r_i)+V(r_{i-1})]/2,\quad
 j_i=-(p_i+p_{i+1})V'(r_i)/2.
$$
Use equilibrium real $L^2$, and write
$$
 Y_i=p_i\partial_{q_i}-U_i\partial_{p_i},\qquad
 A=\sum_iY_i,\qquad S=\gamma\sum_i(1-\mathcal R_i),\qquad L=A-S
$$
where $\mathcal R_i$ reverses $p_i$. Each $Y_i$ is skew by Gibbs integration by parts. We have $Le_i=Ae_i=j_{i-1}-j_i$. The Hamiltonian flow is complete by energy conservation. It acts unitarily, with skew-adjoint generator $A$ on its flow domain. $S$ is bounded at fixed $N$. Thus $L^*=-A-S$ on that domain. Smooth local functions of polynomial growth with polynomially bounded first derivatives belong to the domain by integration along the flow and strong continuity. This includes the rational tests below. Simultaneous reversal of all momenta preserves $S$ and changes the sign of $A$.

For weights $w=(w_i)$ write $F_w=N^{-1/2}\sum_i w_i F_i$ for translates of a local observable, with centering when needed. In particular $J=j_{\bf1}$. Denote by $P$ averaging over all individual reversals, $Q=1-P$. The orthogonal sectors odd at exactly $d$ sites have $S=2d\gamma$.

Set
$$
 \chi=\lim_N N^{-1}\operatorname{Var}\left(\sum_i e_i\right),\qquad
 B=\lim_N \|J\|^2,\qquad
 F_N(\lambda)=\langle J,(\lambda-L)^{-1}J\rangle.
$$
The [limit estimates](limits.md) below give $\chi\ge T^2/2$, $B<\infty$ and the thermodynamic limits needed here. The heat capacity per site is $\chi/T^2$. This follows also by differentiating the finite-volume energy density and using the locally uniform transfer estimates in that appendix. Thus energy density strictly increases with $T$.

## 2. Cancelling the sector not controlled by the noise

A test supported on a single momentum parity can produce an uncontrolled term after application of $A$. Use two sites instead. For $i<j$ in the forward cyclic direction at distance $d\le R$, with $N>2R+2$, put
$$
 g_{i,1}=p_i p_{i+1}/K_i,\qquad g_{i,d}=p_i p_{i+d}\quad(d\ge2),\qquad
 h_{i,d}=(Y_{i+d}-Y_i)g_{i,d}.
$$
Choose finite real coefficients $c_1,\dots,c_R$, $c_1\ne0$. Let $h_i=\sum_d c_d h_{i,d}$ and $\mathcal H_w=h_w$. The two terms in $h_{i,d}$ are each odd at just one site and even elsewhere. When $A$ acts, only the derivative at that same site can land in $P$. Therefore
$$
 PA h_{i,d}=[Y_i,Y_{i+d}]g_{i,d}={\bf1}_{d=1}(p_i^2-p_{i+1}^2).
 \tag{1}
$$
Indeed $[Y_i,Y_j]=U_{ij}(p_j\partial_{p_i}-p_i\partial_{p_j})$ for distinct sites, $U_{i,i+1}=-K_i$, and the other mixed derivatives in this range vanish. The commutator differentiates only momenta. In particular (1) still holds with an arbitrary position multiplier inserted **inside** $g$. We have
$$
 S\mathcal H_w=2\gamma\mathcal H_w,\quad S QA\mathcal H_w=4\gamma QA\mathcal H_w,\quad
 PA\mathcal H_w=c_1 N^{-1/2}\sum_i(w_i-w_{i-1})p_i^2.       \tag{2}
$$
For constant weights the last expression is zero.

The overlap with $J$ does not vanish. Write the unnormalized current as $\sum p_i b_i$ with $b_i=-(V'(r_i)+V'(r_{i-1}))/2$. In the integration by parts against $g_{i,d}$ only cross terms survive. Their coefficient is $\partial_i b_{i+d}-\partial_{i+d}b_i={\bf1}_{d=1}K_i$. Hence
$$
 \langle J,\mathcal H_{\bf1}\rangle=c_1 T^2 .             \tag{3}
$$
This is an exact ring identity, including at strictly positive anharmonicity.

Put $H_c=\lim_N\|\mathcal H_{\bf1}\|^2$, $G_c=\lim_N\|QA\mathcal H_{\bf1}\|^2$ and
$$
 W_c=2\gamma H_c+G_c/(4\gamma),\qquad
 D_-(c)=\frac{c_1^2 T^4}{\chi W_c},\qquad D_+=\frac{B}{2\gamma\chi}.
 \tag{4}
$$
These are static quantities. Only finitely many spatial covariances contribute to $B,H_c,G_c$ by momentum parity. Already $R=1,c_1=1$ gives a strictly positive lower endpoint.

## 3. Conductivity

Write $M_\lambda=\lambda+S$. For any globally odd $J$ we have
$$
 F_N(\lambda)=\sup_{f\ {\rm odd},\, f\in D(A)}
 \{2\langle J,f\rangle-\langle f,M_\lambda f\rangle
                  -\langle Af,M_\lambda^{-1}Af\rangle\}.      \tag{5}
$$
To verify this, decompose $u=(\lambda-L)^{-1}J$ into globally odd and even parts. Then $u_e=M_\lambda^{-1}Au_o$ and $M_\lambda u_o-Au_e=J$. Testing against odd $f$ and completing the square proves (5), with maximum at $u_o$. The upper bound $\|J\|^2/(\lambda+2\gamma)$ follows. Using a scalar multiple of $\mathcal H_{\bf1}$ gives
$$
 F_N(\lambda)\ge
 \frac{c_1^2T^4}{(\lambda+2\gamma)\|\mathcal H_{\bf1}\|^2+
                       \|QA\mathcal H_{\bf1}\|^2/(\lambda+4\gamma)}.
 \tag{6}
$$

By [limits.md](limits.md), $F(\lambda)=\lim_N F_N(\lambda)$ exists for each $\lambda>0$. To pass to zero, if $0<a<b$ then $M_b^{-1}\le M_a^{-1}$ and on odd functions $M_b\le[(b+2\gamma)/(a+2\gamma)] M_a$. Rescaling the trial in (5) gives $(a+2\gamma)F_N(a)\le(b+2\gamma)F_N(b)$. Thus the limit $K=\lim_{\lambda\downarrow0}F(\lambda)$ exists. In particular
$$
 0<D_-(c)\ \le\ D_{\rm GK}=K/\chi\ \le D_+<\infty,\qquad
 \kappa_{\rm GK}=K/T^2 .                                    \tag{7}
$$
The appendix also shows that $2K$ is the limiting variance growth rate of the integrated normalized current. We make no absolute-integrability assertion for the current autocorrelation.

The odd/even variational principle has precedents in [Bernardin and Olla, §§5–6](https://arxiv.org/pdf/1105.0493). Their §6.2 explains the obstruction to a generic lower bound with flips alone in an unpinned model. The step used here to get a positive lower bound is (1)–(3) for the pinned quartic model.

## 4. Diffusive time scale at linear order

For a nonzero lattice wave number $k=2\pi l/N\to0$ take $w_i=\sqrt{2}\cos(ki)$, $d_i=w_{i+1}-w_i$, $a=4\sin^2(k/2)$, so $N^{-1}\sum d_i^2=a$ for all large $N$. Let $E=e_w$, $B_N^0=\|E\|^2\to\chi$. Then $AE=j_d$, $\|j_d\|^2/a\to B$. For each $b>0$ set $\lambda=ba$ and
$$
 u=\lambda(\lambda-L)^{-1}E,\quad M=\langle E,u\rangle,\quad z_N=M/B_N^0.
$$
This is an exponentially averaged energy response. Indeed tilt equilibrium by $\exp(\delta\sum w_i e_i)$ with normalization. At finite $N$ the derivative at $\delta=0$ of the expected energy mode per site at time $t$ is $\langle E,e^{tL}E\rangle$. Thus $z_N$ is its normalized average with density $\lambda e^{-\lambda t}$. The derivative is taken before the large-volume limit.

We claim
$$
 \boxed{\quad\frac{b}{b+D_+}\le\liminf z_N
 \le\limsup z_N\le\frac{b}{b+D_-(c)}.\quad}                   \tag{8}
$$
These are the responses of heat equations at the indicated diffusivities. They need not coincide at fixed nonzero $\beta$.

Testing the resolvent against $u$ and $E$ gives $0\le z_N\le1$ and, with $v=u-z_NE$,
$$
 \|M_\lambda^{1/2}v\|^2=\lambda B_N^0 z_N(1-z_N),\qquad
 \langle j_d,u\rangle=\lambda B_N^0(1-z_N).
$$
Weighted Cauchy–Schwarz against $v$ gives the first inequality of (8), since $S j_d=2\gamma j_d$ and $j_d\perp E$.

For the other bound, (2) gives $PA\mathcal H_d=-ac_1 P_2$ for $P_2=(p^2)_w$. Test the same resolvent against $\mathcal H_d$ to obtain
$$
 ac_1\langle P_2,u\rangle
 =\langle(\lambda+2\gamma)\mathcal H_d+QA\mathcal H_d,v\rangle .
$$
Both terms on the right are orthogonal to $E$, and they are in distinct flip sectors. Their combined squared dual norm for $M_\lambda$ is $a(W_c+o(1))$ by (2) and the finite covariance sums. The [static replacement lemma](replacement.md) gives
$\langle P_2,u\rangle=T^2 z_N+o(1)$.
Squaring, dividing by $a^2$ and passing to any limit $z$ gives
$$
 c_1^2T^4 z^2\le b\chi W_c z(1-z).
$$
This proves (8). Neither ergodicity on a finite energy shell nor a block mixing rate is assumed. The [harmonic comparison](harmonic.md) shows how closely the two endpoints agree near the harmonic chain.

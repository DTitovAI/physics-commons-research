# The onset of upscale flux from the complement of a receiving shell

Denis Titov · Independent researcher · PC-1636 · written partial result

## 1. Scope and normalization

The question concerns a limit of steady turbulent flows. We give a criterion using the histories of just the **other** modes, a conditional exponent law, and error estimates for dropping the direct forcing of the receiver by pairs of three-dimensional modes. We do not determine the critical Rossby number or assert a common exponent for any two experimental systems.

On a periodic box with horizontal periods $2\pi/\kappa$ and vertical period $2\pi H$, consider
$$
 \partial_t u+\mathbb P\nabla\cdot(u\otimes u)+f\mathbb P(e_3\times u)
 =\nu\Delta u-\alpha D u+g. \tag{1}
$$
Here $\mathbb P$ projects onto solenoidal fields, $u$ is real, divergence free and of zero spatial mean, $\nu>0,\ \alpha\ge0$. The projection $D$ retains horizontal, vertically invariant, solenoidal velocities on the shell $|k_h|=\kappa$. It kills the vertical component. There are $m=4$ signed wavevectors. The forcing is an ordinary process supported at $|k|\ge k_f>\kappa$, with mean power $I=\mathbb E (g,u)>0$. Norms and inner products in space use normalized volume. Assume whole, jointly stationary trajectories with the mode equations, finite moments used below, and mean energy inequality
$\nu\mathbb E\|\nabla u\|_2^2+\alpha\mathbb E\|Du\|_2^2\le I$.
Smooth stationary trajectories with the stated moments suffice. There is no stochastic differential forcing term. All assertions condition on such trajectories.

Write bars for vertical means,
$$
 a=Du,\qquad b=\bar u_h-a,\qquad w=u-\bar u,\qquad d=\alpha+\nu\kappa^2.
$$
The fraction $\Phi=d\,\mathbb E\|a\|_2^2/I$ includes molecular dissipation on the receiver. The fraction removed by drag is $(\alpha/d)\Phi$. Define upscale flux as net nonlinear power entering the full ball $|k|\le q$. Its stationary fraction for $\kappa\le q<k_f$ is
$$
 \mathcal F(q)=\Phi+\frac{\nu}{I}\mathbb E
 \|\nabla(\mathbb P_{\le q}-D)u\|_2^2,\qquad
 0\le \mathcal F(q)-\Phi\le \frac{\nu q^2}{I}\mathbb E\|u\|_2^2. \tag{2}
$$
This follows by the energy equation of the finite ball, since the Coriolis term is skew and acts mode by mode. It includes any small vertical wavenumbers. Thus our order parameter controls an interval of fluxes whenever the remainder is small. To resolve a vanishing law one needs a remainder small **relative to** that law.

## 2. An observation theorem

On the real receiver space use
$$
 M_b e=-D[(b\cdot\nabla)e+(e\cdot\nabla)b],\quad
 B=-D\nabla\cdot(b\otimes b),\quad
 W=-D\nabla\cdot\overline{w_h\otimes w_h},\quad F=B+W .
$$
All three coefficients use only the complement of $D$. In particular the vertical mean vertical velocity drops out by vertical averaging the divergence. Rotation on these horizontal modes projects to zero.

**Theorem 1.** The solution operator $O(t,s)$ of $\partial_t O=M_{b(t)}O$, $O(s,s)=1$, is orthogonal. For every $T>0$, form
$$
 z_j(t,T)=\int_{t-T}^t e^{-d(t-s)}O(t,s)j(s)\,ds,\qquad j=B,W .
$$
Then the observable $A_T=(d/I)\mathbb E\|z_B+z_W\|_2^2$ satisfies
$$
 (1-e^{-dT})^2\Phi\le A_T\le (1+e^{-dT})^2\Phi . \tag{3}
$$
For a family with $T=c/d$, fixed $c>0$, a zero limit, a positive lower limit or a power law up to factors is equivalent for the two quantities. For $dT\to\infty$ the relative error tends to zero wherever $\Phi>0$.

*Proof.* Any receiver field $e$ is a planar curl of a stream function whose Laplacian is $-\kappa^2$ times itself. Its vorticity is a multiple of that stream function. Thus the curl of $(e\cdot\nabla)e$ vanishes and the mean is zero, so its solenoidal projection vanishes. Integration by parts gives $(e,M_be)=((e\cdot\nabla)e,b)=0$. Polarizing proves skew symmetry. Projecting (1) now gives exactly
$$
 \dot a+da=M_b a+B+W. \tag{4}
$$
Variation of constants gives $z_B+z_W=a(t)-e^{-dT}O(t,t-T)a(t-T)$. Apply both triangle inequalities in the Hilbert space of random receiver fields, using stationarity. This proves (3), with no decorrelation assumption. The argument also works on a single planar circle of another radius, with the corresponding damping and no direct forcing on it. The interpretation (2) requires that the only drag within the ball be the specified receiver drag. $\square$

For example, let $r_j^2=(d/I)\mathbb E\|z_j\|_2^2$ and let $\rho$ be the real, uncentered correlation of the two response vectors in this Hilbert space. Then
$$
 A_T=(r_B-r_W)^2+2r_Br_W(1+\rho). \tag{5}
$$
Set the cross product to zero if either norm vanishes. When both norms stay between positive constants, a continuous disappearance requires both matching of norms and anti-alignment. If $|r_B-r_W|\asymp\delta^h$ and $1+\rho\asymp\delta^j$ for distance $\delta\downarrow0$ on the active side, the exponent is $\min(2h,j)$. Here and below $\asymp$ denotes two-sided bounds by fixed positive factors. This diagnostic distinguishes competing responses, even if neither disappears separately. The squared responses are not signed work rates. A finite window refers to the data used per realization, with expectations still required.

## 3. Which time scales control a continuous onset?

Let $\mathcal R j=z_j(t,\infty)$ and $\Phi_j=(d/I)\mathbb E\|\mathcal R j\|_2^2$ for $j=F,B$. In particular $\Phi_F=\Phi$. Assume square integrability and continuous correlations. Define the scalar autocorrelation **after transport**
$$
 C_j(s)=\mathbb E(j(t),O(t,t-s)j(t-s)).
$$
Extend the propagator by its inverse to either time ordering. Transporting a collection of vectors to a common time realizes the correlation matrix as an expected Gram matrix. Stationarity gives dependence on lag alone. By the spectral representation of continuous positive definite functions, $C_j(s)=\int e^{i\omega s}d\mu_j(\omega)$ for a finite positive even measure. Expanding the square, using the cocycle and integrating the two exponential kernels gives
$$
 \Phi_j=I^{-1}\int\frac{d}{d^2+\omega^2}\,d\mu_j(\omega). \tag{6}
$$
All integrals converge absolutely before interchanging expectation and the time integrals by Cauchy–Schwarz. For $B$ the measure needs just the planar complement $b$.

**Theorem 2.** Work in fixed time units and take $d\to0$. Write $N(x)=\mu_j([-x,x])/I$. Suppose uniformly in a family
$$
 N(x)\asymp A x^p\quad(d\le x\le1),\quad
 I^{-1}\int_{|\omega|>1}\omega^{-2}\,d\mu_j\le C A,
 \qquad A>0,\quad p\ge0 .
$$
Then
$$
 \Phi_j\asymp
 \begin{cases}
 A d^{p-1} &p<2,\\
 A d\log(1/d)&p=2,\\
 A d &p>2.
 \end{cases} \tag{7}
$$
For $p<2$, if additionally $N(dx)/(Ad^p)\to c x^p$ for every fixed $x>0$ (argument $d$ times $x$), the ratio $\Phi_j/(Ad^{p-1})$ tends to $c\int_0^\infty 2x^{p+1}(1+x^2)^{-2}dx$.

*Proof.* For frequencies up to one, represent the decreasing kernel by its value at one plus the integral of its negative derivative. This part equals
$$
 \frac{d\,N(1)}{d^2+1}+\int_0^1\frac{2\,d\,r}{(d^2+r^2)^2}N(r)\,{\rm d}r ,
$$
where the numerator of the integrand is $2\cdot d\cdot r$. Below $d$ bound $N(r)$ above by $N(d)$. Between $d$ and one the integral is comparable to $Ad\int_d^1 r^{p-3}{\rm d}r$. The tail is at most $CAd$. These comparisons prove all three cases including a possible atom at zero. For the limit set $r=dx$ and dominate the rescaled integrand by a constant times $x\max(1,x^p)/(1+x^2)^2$. $\square$

For example for $j=F$, if $A\asymp\delta^\beta$ and $d\asymp\delta^\gamma$ with $\gamma>0$, the exponent is $\beta+\gamma(\min(p,2)-1)$ with the indicated logarithm at two. A prediction that diverges contradicts $\Phi\le1$ and excludes the input assumptions. A nonvanishing active-side lower bound separated from a zero inactive side implies a jump. To infer continuity one also needs a zero inactive limit. Two systems meeting these hypotheses with matching exponents share this conditional scaling. The hypotheses are measurements on the complementary modes. They do not follow from a value of rotation or thickness alone.

## 4. When can the vertical pairs be omitted?

For this step suppose
$$
 \operatorname*{ess\,sup}\|u\|_2\le U,\quad
 P=(\mathbb E\|u\|_4^4)^{1/2},\quad G=(\mathbb E\|g\|_2^2)^{1/2},\quad
 \ell=(\mathbb E\|\nabla w\|_2^2)^{1/2}\le\sqrt{I/\nu}.
$$
These are bounds on the actual flow. In particular $P$ is an extra assumption in an asymptotic family. Put $C=\sqrt m\,\kappa U$. Consider the signed power fraction $\Psi=\mathbb E(a,W)/I$. For $f>0$, $L>2\kappa$, define
$$
 R_L=L^2(P+\nu\ell)+LG,\qquad
 E_L(h)=\frac{\kappa\ell^2}{(L-\kappa)^2}
       +\frac Hf\left(\ell R_L+\frac h2\ell^2\right).
$$
**Theorem 3.** The following bounds hold simultaneously:
$$
 |\Psi|\le\frac{\sqrt m U}{I} E_L(d+C),\qquad
 |\Phi-\Phi_B|\le\frac{\sqrt m U}{I}(1+C/d)E_L(2d+2C). \tag{8}
$$
There is no division by the difference between two wave frequencies. For all $f$, including zero, the same two inequalities hold on replacing each $E_L$ by $\kappa H^2\ell^2$. Here $\Phi_B$ uses the actual $b$ history, including its indirect response to $w$. Replacing $b$ by a solution of an uncoupled planar equation is outside the conclusion.

*Proof.* Each projected product has at most $m$ output coefficients. For example $\|D(X\times Y)\|_2\le\sqrt m\|X\|_2\|Y\|_2$. Putting an output derivative on a tensor product costs at most $\kappa$ here. Consequently
$$
 \|M_b\|\le 2C,\quad \|B\|_2\le CU,\quad
 \|\dot a\|_2\le(d+C)U,\quad
 \|\mathcal RB\|_2\le CU/d.
$$
The derivative estimate uses the unsplit nonlinearity of (1). Also $\|W\|_2\le\sqrt m\,\kappa\|w\|_2^2$. Vertical Poincaré and $\mathbb E\|\mathcal R W\|_2\le \mathbb E\|W\|_2/d$ give the all-$f$ version, using $a=\mathcal RB+\mathcal RW$.

To improve this estimate set $v=\mathbb P_{\le L} w,\ \zeta=\nabla\times v$ and $W_L=D\overline{v\times\zeta}$. With full velocities the vertical average of the Lamb vector gives exactly $W$ since the gradient part projects out. For any omitted pair adding up to a receiver wavevector, at least one length exceeds $L$ and both exceed $L-\kappa$. In the **divergence** form, bound the restricted convolution at each output by Cauchy–Schwarz on those tails. Each ordered pair is counted once. Thus
$$
 \mathbb E\|W-W_L\|_2\le\sqrt m\,\kappa\ell^2/(L-\kappa)^2. \tag{9}
$$

Taking curl in the retained vertically varying modes gives
$\dot\zeta-f\partial_z v=R$ with $(\mathbb E\|R\|_2^2)^{1/2}\le R_L$.
Indeed the nonlinear tensor costs two derivatives, the viscous term at most $L^2$ times the vorticity norm, and the forcing one derivative. The receiver drag vanishes. The minus sign follows from $\nabla\times(e_3\times v)=-\partial_z v$.

Write $J=\partial_z^{-1}$ on nonzero vertical frequencies, of norm at most $H$. The pairing $D\overline{(JX)\times Y}$ is symmetric in $X,Y$ by vertical integration by parts and antisymmetry of the cross product. Set
$$
 Q=\tfrac12D\overline{(J\zeta)\times\zeta},\qquad
 X=D\overline{(JR)\times\zeta}.
$$
Then
$$
 fW_L=\dot Q-X,\qquad
 \mathbb E\|Q\|_2\le \sqrt m H\ell^2/2,\qquad
 \mathbb E\|X\|_2\le \sqrt m H R_L\ell. \tag{10}
$$
This uses the primitive on the retained modes only. Applying it first to the entire nonlinearity would demand regularity not used here.

For signed work use $\mathbb E(a,\dot Q)=-\mathbb E(\dot a,Q)$ by stationarity, along with (9). For the response integrate the kernel by parts:
$$
 \mathcal R\dot Q=Q-\mathcal R[(d\,\mathrm{Id}-M_b)Q].
$$
The distant boundary term vanishes in mean by exponential damping. Thus
$d\,\mathbb E\|\mathcal R W\|_2\le\sqrt m E_L(2d+2C)$.
Pair $a-\mathcal RB$ with $a+\mathcal RB$ to obtain the second inequality of (8). $\square$

One can likewise replace $\Phi_B$ by the finite-history estimate of Section 2 with just $B$, bounding it between $(1\pm e^{-dT})^2\Phi_B$ by applying the argument to $\mathcal RB$.

### A simultaneous high-Reynolds-number and large-box limit

Use fixed injection units $k_f=1$, $I\asymp1$. Suppose $d\to0,\ \nu/d\to0$, and
$$
 \kappa\lesssim d^{3/2},\quad U\lesssim d^{-1/2},\quad
 P\lesssim d^{-1},\quad G\lesssim1,\qquad
 Z=f\sqrt d\,\nu^{3/2}/H\to\infty.
$$
With $L=\sqrt{d/\nu}\,Z^{1/4}$ one has $C=O(d)$, $R_L=O(Z^{1/2}/\nu)$. The two terms in $U E_L(O(d))$ are each $O(Z^{-1/2})$ or smaller. Hence
$$
 |\Psi|=O(Z^{-1/2}),\qquad
 \sup_{\kappa\le q<1}|\mathcal F(q)-\Phi_B|
   =O(Z^{-1/2}+\nu/d). \tag{11}
$$
The thin-domain alternative gives $O(dH^2/\nu+\nu/d)$ for the second bound at any rotation rate. No scale-locality closure is used. If $\Phi_B$ dominates the error, the entire interval inherits its leading law, including the logarithmic case of (7). If $\Phi_B$ tends to zero with error tending to zero, the flux tends to zero even when a relative exponent is unresolved. The assumptions allow $\kappa$ comparable to $d^{3/2}$, where the crude bound on total nonlinear power is of order one. For $\kappa=o(d^{3/2})$ that crude bound already forces vanishing flux under the assumed velocity bound.

This result does not suppress the effect of vertical modes on the intervening planar modes $b$. In particular it does not predict the spectrum of the transported forcing from a control parameter. It isolates where such a prediction is needed.

## 5. A limitation demonstrated by exact driven solutions

High Reynolds number, wide separation, stationarity, even the same complement energy spectrum, do not by themselves enforce a critical exponent. Here is a check on what any turbulence hypothesis would have to add. The examples are coherent steady solutions, with different prescribed forces. They do not exhibit developed turbulence.

Take $H=1,\ \nu=d=\epsilon,\ \kappa=\epsilon^{3/2},\ \alpha=d-\nu\kappa^2,\ f=\epsilon$ for $0<\epsilon<1/2$. Write $x=X_1$ and $z=X_3$ in physical box coordinates. With $c=\cos\theta$ set
$$
 u=\epsilon^{-1/2}\left(\cos z,\ \tfrac c2\sin(\kappa x)
             +\cos(\kappa x)\cos(z+\theta),\ 0\right).
$$
This velocity is solenoidal. Define the fixed spatial force by the stationary residual of (1). The mean nonlinearity is exactly $-\kappa c\sin(\kappa x)e_2/(2\epsilon)$, which cancels the receiver damping in the residual. There are no other mean terms. Projection kills the mean Coriolis term. All forcing is on vertical frequencies $\pm1,\pm2$ with horizontal length at most $\kappa$, so $k_f=1$ works and $\|g\|_2=O(\sqrt\epsilon)$. Translations can be randomized jointly with the force for spatial homogeneity.

The Reynolds number based on the rms speed and the forcing scale diverges, while the box scale diverges relative to the forcing scale. For each $\epsilon$, all complementary modal energies are independent of $\theta$. Yet $b=0$ and the exact drag-plus-viscous fraction on the receiver equals the entire plateau for $\kappa\le q<1$:
$$
 I=\frac{c^2}{8}+\frac34+\frac{\kappa^2}{4},\qquad
 \Phi=\Psi=\frac{c^2}{6+2\kappa^2+c^2}.
$$
Indeed the vertical cosine contributes $1/2$ to molecular dissipation outside $D$ and the product of cosines contributes $(1+\kappa^2)/4$. This also checks (6) at a zero-frequency atom. Choosing $c=\delta^{h/2}$ on $0<\delta\le1$ and zero on the inactive side realizes any exponent $h>0$ in this enlarged class. Even analytic active-side choices $c=\delta$ and $c=\delta^2$ give different exponents. These are changes of phase in a family of prepared forces. The calculation does not assert tunability under a fixed turbulent forcing protocol. The example explains why the transported forcing in (6) retains phase information.

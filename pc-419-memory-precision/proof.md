# Finite-window current precision with retained memory

## 1. Setup and a variance identity

For [PC-419](https://openrsi.foundation/openrsi-physics/#commons/p/PC-419) we give bounds requiring only first-moment backward evolutions, applied to actual reservoir energy differences and to continuous records. The quantum memory remains part of the propagator. The observed subsystem and the observed record need not be Markovian. The strongest entropy-only reductions below have additional stationarity and balance assumptions. Natural logarithms, $k_B=\hbar=1$.

Consider $N$ contacts on a system including its retained memory. A contact has Kraus amplitudes $K_y$ with $\sum_y K_y^\dagger K_y=I$, real mark $c_y$ and map $P(X)=\sum_y K_y^\dagger X K_y$. Write $K$ for the column, so $K^\dagger W=\sum_y K_y^\dagger W_y$. Unrecorded indices are included, with marks independent of their values. The column implements an isometry even when the indices are never read. Maps and marks can depend on the step $t=0,\ldots,N-1$. Let $\rho_t$ be the unconditional incoming state, $\rho_{t+1}=P_t^*(\rho_t)$, $j_t=\sum c_y K_y^\dagger K_y$, $\mu_t=\operatorname{Tr}\rho_t j_t$, and $J=\sum c_y$ over the contacts. Put
$$
 u_N=0,\qquad u_t=j_t-\mu_t I+P_t(u_{t+1}),\qquad
 D_{t,y}=(c_y-\mu_t)K_y+u_{t+1}K_y-K_y u_t .
$$
Use $\langle X,Y\rangle_t=\operatorname{Re}\operatorname{Tr}\rho_t X^\dagger Y$ for columns or ordinary operators, with the corresponding norm. Then
$$
 K^\dagger D_t=0,\qquad
 \operatorname{Var}J=\|u_0\|_0^2+\sum_t\|D_t\|_t^2.                 \tag{1}
$$
Indeed in the product isometry the centered current times the output vector is the sum of the vector with $u_0$ applied initially and the $N$ vectors with one $K$ replaced by $D_t$. The potential insertions telescope. In every cross term contract from the last step backwards to the last differing insertion. It vanishes by the first identity. Purification handles a mixed input. The variance is for the classical observed current, since the record indices are orthogonal.

This calculation holds on separable spaces for countable sums or measurable columns in a direct integral, assuming bounded second-moment operators $\sum c_y^2 K_y^\dagger K_y$ at each finite step. All column products then exist as bounded quadratic forms by Cauchy-Schwarz. Alternatively apply the inequalities in finite boxes and require the displayed scalar costs and first two moments to converge. An illustration with an unbounded spectrum and a continuum limit is in Section 4.

For any test column $W_t$, let $\Gamma_t=K^\dagger W_t$. Orthogonal projection gives the following useful nonstationary version
$$
 \operatorname{Var}J \ \ge\ \|u_0\|_0^2+
 \frac{(\sum_t\langle W_t,D_t\rangle_t)^2}
 {\sum_t(\|W_t\|_t^2-\|\Gamma_t\|_t^2)}.                            \tag{2}
$$
Use zero for a zero-over-zero projection throughout. One may use separate quotients on disjoint sets of steps. The activity test $W_y=\mathbf1_{c_y\ne0}K_y$ costs the probability of an active step minus the squared norm of its effect. For matrix-element tests in bases diagonalizing the incoming and outgoing states, $W_{y,ji}=h_{y,ji}K_{y,ji}$, the raw cost is $\sum F h^2$ with $F_{y,ji}=\pi_{t,i}|K_{y,ji}|^2$ and eigenvalues $\pi_{t,i}$. In the numerator the diagonal terms are the classical weighted sum of $c_y-\mu_t+(u_{t+1})_{jj}-(u_t)_{ii}$ against $F h$. The rest is the signed contribution of the off-diagonal future current. This uses a resolution of amplitudes for the proof. No intermediate measurement in the system bases is performed.

For a nonstationary thermal contact, let a finite-box bath initially be Gibbs, or a product of Gibbs factors. The indices $y=(l,m)$ label incoming and outgoing energy eigenvectors. Take $K_y=\sqrt{w_l}\langle m|U|l\rangle$ with $w$ the Gibbs probabilities. Use for $R_{y,ji}$ the reverse transition with $U^\dagger$, incoming system weight $\pi_{t+1,j}$ and bath weight $w_m$. Then
$$
 D(F\|R)=S(\rho_{t+1})-S(\rho_t)+\sum_\alpha\beta_\alpha\mathbb E Q_\alpha ,
$$
where positive heat goes into a bath. This follows by cancellation of the common squared matrix element. For $h=(F-R)/(F+R)$ the cost before projection is at most $\sum (F-R)^2/(F+R)\le [D(F\|R)+D(R\|F)]/2$ by the scalar log inequality. This supplies a protocol-dependent entropy test of (2). Use Radon-Nikodym densities relative to the sum of the two laws and take $h=0$ off their support. The thermodynamic interpretation needs the specified preparation, reverse and finite entropies or controlled finite-volume limits. No identification of a coarse record divergence with total dissipation is assumed.

## 2. A stationary flux bound with a boundary correction

Now use the same contact with invariant input $\rho=\sum_i\pi_i|i\rangle\langle i|$. Pair the marks by an involution $y\mapsto\bar y$ with $c_{\bar y}=-c_y$. Use an invariant reference measure for marks, incorporating densities in the amplitudes. Pair an edge $e=(i,y,j)$ with $\bar e=(j,\bar y,i)$. Write
$$
 F_e=\pi_i |K_{y,ji}|^2,\quad h_e=\frac{F_e-F_{\bar e}}{F_e+F_{\bar e}},\quad
 p=\sum F_e h_e^2=\sum F_e h_e,\quad W_{y,ji}=h_eK_{y,ji}.
$$
All sums count both orientations. Let $\Gamma=K^\dagger W$, $b=\operatorname{diag}\Gamma$, $B=b-pI$. The diagonal is real. The signed off-diagonal term is
$$
 C=\sum_t\langle W,u_{t+1}^{\perp}K-Ku_t^{\perp}\rangle_\rho,\qquad
 u^\perp=u-\operatorname{diag}u .
$$
This is basis dependent in degenerate subspaces. Choose a basis first and use it throughout. Two finite-window inequalities are
$$
 \operatorname{Var}J\ \ge\ \|u_0\|_\rho^2+
 \frac{[N\mu(1-p)+C-\langle B,u_0\rangle_\rho]^2}{N(p-\|\Gamma\|_\rho^2)},    \tag{3}
$$
$$
 \operatorname{Var}J\ \ge\
 \frac{[N\mu(1-p)+C]^2}{N(p-\|\Gamma\|_\rho^2)+\|B\|_\rho^2}.               \tag{4}
$$
In particular the denominator in (4) is at most $Np(1-p)-(N-1)\|B\|_\rho^2$.

To prove these, pair orientations to obtain $\sum F h c=\mu$. The outgoing sum of $F h$ at $i$ equals $\pi_i b_i$. Outgoing minus incoming is $\sum_{e:i\to *}(F_e+F_{\bar e})h_e=\sum_{e:i\to *}(F_e-F_{\bar e})=0$ by stationarity. Thus the diagonal terms telescope to $-\langle B,u_0\rangle_\rho$ since $\operatorname{Tr}\rho u_t=0$. This gives (3). Test the full orthogonal sum in (1) also against initial $B$ to get (4). Finally $\|\Gamma\|_\rho^2\ge\|b\|_\rho^2=p^2+\|B\|_\rho^2$. Equalities in the projection bounds require proportionality, in the weighted space, of the tested vector to the respective projected test. The examples below attain them.

The activity $a$ is the mass on any reversal-invariant set outside which $h=0$ (take all edges if necessary). Put $\Sigma=\sum F_e\log(F_e/F_{\bar e})$. With $\ell(x)=2\sqrt{x}\operatorname{artanh}\sqrt{x}$ we have
$$
 0\le p\le a,\qquad a\,\ell(p/a)\le\Sigma,\qquad 2p\le\Sigma.             \tag{5}
$$
Indeed $\Sigma=\sum F_e\ell(h_e^2)$, and the series of $\ell$ has nonnegative coefficients. The zero-mass and infinite-cost conventions follow by continuity. Under reciprocal amplitudes $|K_{y,ji}|^2=e^{s_y}|K_{\bar y,ij}|^2$ the system probability terms cancel and $\Sigma=\sum F_e s_y$. With thermal energy-conserving contacts as below, $s_y$ is the bath entropy increment. With only statistical pairing it is a flux divergence. Distinguish these cases. When $C=0$ and $0<p<1$, (4) implies $(\mathbb E J)^2/\operatorname{Var}J\le Np/(1-p)$. With coherence keep the signed correction before squaring.

The projection and the correction are computable from **first** moments. For a conservative version, set $v=j-\mu I$, let $\mathcal D$ remove off-diagonal entries and define $d=\|(1-\mathcal D)v\|_\rho$, $\epsilon=\|(1-\mathcal D)P\mathcal D\|_{\rho\to\rho}$. The unital Schwarz inequality gives $\|P\|_{\rho\to\rho}\le1$ by stationarity. For $m=N-t$,
$$
 \|u_t^\perp\|_\rho\le m d+\epsilon m(m-1)\|v\|_\rho/2.
$$
This follows by induction since $\|u_t\|\le m\|v\|$. Bound $|C|$ by $\sqrt p\sum_t(\|u_{t+1}^\perp\|_\rho+\|u_t^\perp\|_\rho)$, using stationarity again. A bound on the absolute correction is subtracted from the absolute main term with a positive part before squaring.

## 3. Continuous jump and quadrature monitoring

On the enlarged system let
$$
 \mathcal L X=i[H,X]+\sum_y(L_y^\dagger X L_y-\tfrac12\{L_y^\dagger L_y,X\}).
$$
Take bounded piecewise continuous coefficients on a finite interval and a finite number of channels. The retained coupling in $H$ can have any finite strength. In jump channels count increments $c_y$, in homodyne channels integrate $r_y\,dY_y$ with unit vacuum noise convention, absorbing phases in $L_y$. Unmonitored channels can be included as jumps of weight zero. The drift operator is
$j=\sum_{\rm jump}c_y L_y^\dagger L_y+\sum_{\rm hom} r_y(L_y+L_y^\dagger)$.
Let $\dot\rho=\mathcal L^*\rho$ and $\mu(t)=\operatorname{Tr}\rho(t)j(t)$. Solve backwards
$$
 -\dot u=\mathcal L u+j-\mu I,\qquad u(T)=0.
$$
Use
$$
 D_y(t)=
 \begin{cases}
 c_y L_y+[u,L_y]&\text{jump},\\
 r_y I+[u,L_y]&\text{homodyne}.
 \end{cases}
$$
Then
$$
 \operatorname{Var}J=\|u(0)\|_0^2+\int_0^T\|D(t)\|_t^2\,dt.             \tag{6}
$$

The measurement convention weights each output by the generating factor $\exp(z\,dJ)$. In a backward propagator the generator gains
$\sum_{\rm jump}(e^{zc_y}-1)L_y^\dagger X L_y$ and
$\sum_{\rm hom}[z r_y(L_y^\dagger X+XL_y)+z^2r_y^2 X/2]$, and $-z\mu X$ for centering. These follow from the jump amplitude $\sqrt{dt}\,L_y$ and, for homodyne, the Gaussian reference increment $dY$ with amplitude term $L_y dY$ and $(dY)^2=dt$. The common drift amplitude is $(-iH-\sum L_y^\dagger L_y/2)dt$. Equivalently these tilted propagators specify the monitored output law. The first derivative of the backward solution with terminal identity is $u$. If the second derivative is $v$, then
$$
 -(\partial_t+\mathcal L)v=\sum_{\rm jump}(c_y^2 L_y^\dagger L_y+2c_y L_y^\dagger u L_y)
 +\sum_{\rm hom}(r_y^2 I+2r_y(L_y^\dagger u+uL_y))-2\mu u .
$$
Subtract the equation for $u^2$ using
$\mathcal L(u^2)-(\mathcal L u)u-u\mathcal L u=\sum [u,L_y]^\dagger[u,L_y]$.
This leaves $\sum D_y^\dagger D_y$ on the right. Integrate against $\rho(t)$ to obtain (6). Boundedness permits differentiation by the norm-convergent propagator series. No measurement of the retained memory is needed.

**Kinetic test.** On any channels project $D$ onto a square-integrable field $W$ using the real integrated inner product. Their contribution is at least $(\int\langle W,D\rangle)^2/\int\|W\|^2$. Take $W=L$ on counted jumps, $W=2L$ on measured homodyne channels and zero elsewhere. The numerator before squaring is $\mathbb E J+\int\langle W,[u,L]\rangle$. The cost is the total monitored jump activity plus four times integrated homodyne-channel intensity in this convention. For a classical stationary counting process with all jumps monitored and diagonal potential, the commutator pairing vanishes by flow conservation, giving the usual precision bound by activity. A coherent output with $L=\alpha I$, real $\alpha\ne0$, and a constant quadrature weight attains the homodyne factor, with mean $2r\alpha T$ and variance $r^2 T$.

**Stationary entropy test.** Suppose all channels have jump form with paired weights and a stationary state. Replace $K_y$ by $L_y$ in $F,h,W,p$ of Section 2. Now $p,a,\Sigma$ are rates. Incoming and outgoing total rates agree at each eigenstate by the diagonal of $\mathcal L^*\rho=0$, even with a coherent Hamiltonian. Thus the diagonal potential drops out pointwise. Take any subset $Z$ of channels with vanishing test and write
$$
 C_T=\int_0^T\langle W,[u^\perp,L]\rangle_\rho\,dt.
$$
For $p>0$,
$$
 \operatorname{Var}J\ \ge\
 \|u(0)\|_\rho^2+\int_0^T\sum_{y\in Z}\|D_y\|_\rho^2dt
       +\frac{(T\mu+C_T)^2}{Tp}.                                    \tag{7}
$$
The first two terms may be discarded separately. Inequality (5) holds for rates. In a stationary classical jump chain with rank-one state transitions $u$ is diagonal in the classical basis. Thus precision is at most $Tp\le T\min(a,\Sigma/2)$, with the joint inverse-$\ell$ bound from (5) also available. For a thermal interpretation require local balance for the actual channels and include work sources if used.

**Finite horizon with memory.** A hidden two-state controller $m=\pm1$ flips symmetrically at rate $\kappa>0$. Its jumps are $\sqrt\kappa\,|-m\rangle\langle m|$ times identity. Use a system qubit and retained qubit with swap $S$ and Hamiltonian $gS$. Conditional on $m$, the two transfer channels have operators
$$
 L_{m,\pm}=\sqrt{a_m(1\pm\eta)/2}\,|m\rangle\langle m|\otimes S ,
 \qquad a_m=a_0+m b,\quad 0<|b|<a_0,\quad 0<\eta<1 .
$$
Count $\pm E$ for them, zero for flips. One can discard the controller label. The joint maximally mixed state is stationary. Use its computational basis. Here $p=a_0\eta^2$, $\mu=E a_0\eta$, $\Sigma=2a_0\eta\operatorname{artanh}\eta$, and $u(t)=E\eta b\,m(1-e^{-2\kappa(T-t)})/(2\kappa)$ on each controller sector. Accordingly $C_T=0$. On transfer channels $D=(E/\eta)W$ and the flips belong to $Z$, so (7) is an equality. In particular
$$
 \operatorname{Var}J=E^2\left[a_0 T+2\eta^2 b^2
 \left(\frac{T}{2\kappa}-\frac{1-e^{-2\kappa T}}{4\kappa^2}\right)\right]. \tag{8}
$$
Independently, conditional on the telegraph path the signed counts are differences of independent Poisson counts. The intensity covariance is $b^2e^{-2\kappa |s-t|}$, giving (8). For $b=0$ the signed Poisson stream attains the bare joint bound including (5). At fixed $b$ the excess variance vanishes as $\kappa\to\infty$. For independently prepared inputs with maximally mixed memory the difference of two reduced system states is multiplied by
$$
 \tfrac12[1+\cos(2gt)\,\mathbb E\exp(-2\int_0^t a_{m(s)}ds)].
$$
Indeed the parity of the total count determines the extra swap and the partial-swap commutator with the mixed memory is zero. For $g>0$ this factor is below $1/2$ at $\pi/(2g)$ and above it at $\pi/g$. This excludes divisibility by positive trace-preserving reduced propagators. The current correlations and this revival have distinct causes.

## 4. Energy TPM on oscillator reservoirs

Use disjoint pairs of hot and cold oscillators of matching gaps $E_t>0$ with Gibbs factors at $0<\beta_h<\beta_c$. Only two measurements of the total cold energy are necessary, before and after the entire sequence. The incoming Gibbs product is diagonal in the packet basis, and tracing the final spectral projector sums over orthogonal final labels. Since a used pair never interacts again, expanding both ends in the product basis gives exactly the instrument sum for the total heat. No intermediate pinching of the retained system is permissible. The same reasoning applies to arbitrary packet degeneracies with the specified diagonal input.

An explicit finite-strength contact rotates each orthogonal pair
$$
 |2l+1,2k\rangle \longleftrightarrow |2l,2k+1\rangle,\qquad k,l\ge0,
$$
with off-diagonal amplitude $i\sqrt{\tau_{tm}}S$ and diagonal amplitude $\sqrt{1-\tau_{tm}}I$ conditional on a retained label $m$. Take identity on the remainder. Here $S$ is the system-memory swap above. This direct sum is unitary and commutes with bare bath energy and $gS$, even at $\tau=1$. Let $m$ have any fixed distribution on finitely many values, with system and memory maximally mixed. The state is invariant. The controller and qubits may be oscillator registers encoded in invariant subspaces. The baths themselves have unbounded occupation and all the displayed pairs participate.

Writing $x=e^{-\beta_h E_t}$, $z=e^{-\beta_c E_t}$, the probabilities of cold heat $\pm E_t$ conditional on $m$ are
$$
 f^+_{tm}=\frac{\tau_{tm}x}{(1+x)(1+z)},\qquad
 f^-_{tm}=\frac{\tau_{tm}z}{(1+x)(1+z)}.
$$
These follow by summing the odd-even geometric series. Let $a_{tm}=f^+_{tm}+f^-_{tm}$, $\eta_t=(x-z)/(x+z)$, $p_{tm}=a_{tm}\eta_t^2$, $\mu_{tm}=E_t a_{tm}\eta_t$. Both signs act by the swap on the retained qubits and leave the controller fixed. Off-diagonal system coherences cannot change these probabilities. Conditional on $m$ the heat increments are independent. The entropy cost per contact is $(\beta_c-\beta_h)\mathbb E_m\mu_{tm}$ and (5) is sharp with activity $\mathbb E_m a_{tm}$. In the product basis the paired test on a transfer equals $\pm\eta_t$ and is zero otherwise. Its $\Gamma_t$ is diagonal with entries $p_{tm}$. The potentials are the remaining conditional mean heats minus their prior mean, so
$$
 D_t=(E_t/\eta_t)(W_t-K_t\Gamma_t).
$$
Projecting separately at each step in (2) therefore attains equality:
$$
 \operatorname{Var}J
 =\operatorname{Var}_m\!\left(\sum_t\mu_{tm}\right)
 +\sum_t E_t^2\mathbb E_m[a_{tm}-a_{tm}^2\eta_t^2].                    \tag{9}
$$
For identical contacts (3) is exact even when signed heat increments have serial correlations through the intensity. With constant activity (4) is exact as well. In particular the bare finite-step factor $1-p$ cannot in general be removed from the precision denominator.

**Infinite reservoirs.** Keep a fixed strongly coupled pair, for example $\tau_{*m}=1$, and append $M$ pairs with energies at midpoint mesh points of a compact positive interval, using normalized uniform measure $d\nu(E)$. Put $\tau_{tm}=\alpha_m(E_t)/M$ for bounded strictly positive continuous functions and sufficiently large $M$. Let $a_m(E)=\alpha_m(E)(x+z)/[(1+x)(1+z)]$. At each energy define the sign weights $(1\pm\eta(E))/2$. The limiting heat law, conditional on $m$, is the convolution of the fixed-contact heat with a compound Poisson law with jump measure
$$
 \int a_m(E)\left(\frac{1+\eta(E)}2\delta_E+
                 \frac{1-\eta(E)}2\delta_{-E}\right)d\nu(E).
$$
Indeed the appended characteristic function is a product of $1+O(1/M)$ factors, with logarithm equal to the sum of their increments up to $O(1/M)$ uniformly on compact complex frequency sets. Riemann convergence and analyticity give the first two moments as well. In (9) the appended conditional means sum to $\int E a_m(E)\eta(E)d\nu$ in the limit and the conditional variance contribution tends to $\int E^2 a_m(E)d\nu$. The entropy and activity converge by the same argument. This proves equality in the limit of the resolved bounds for **the measured total heat**. There is a continuous component in the heat distribution and possibly atoms, including a no-transfer event. No density matrix for an infinite Gibbs bath or subtraction of two divergent expectations is used. This is a specified box limit with fresh pairs.

There is also a continuous-variable **retained** realization. Replace the controller by an oscillator with diagonal, strictly positive normalized probabilities $w_m$ on $m=0,1,\dots$, for example $2^{-m-1}$. Use uniformly bounded activity profiles as above, e.g. $\alpha_m(E)=1+2^{-m}E/(1+E)$. Formula (9) and the limit follow by conditioning and dominated convergence. To allow changes of the oscillator occupation itself, one may additionally draw an independent completely mixing thermal replacement of this controller between contacts. Such unmeasured reset channels are included in (1)-(2), but (9) assumes a fixed controller.

**Markov limit.** With one frequency and one activity, choose $\tau$ so $a=\lambda\,\Delta t$, and $N\Delta t=T$. Then (9) tends to $E^2\lambda T$ and the mean to $E\eta\lambda T$. The signed Poisson law follows from the same product formula. Choosing $a_m\Delta t$ conditional on the controller and adding independent flip steps with probability $\kappa\Delta t$ gives the classical record limit of (8). The two tilted controller matrices have product $I+\Delta t(G_{\rm flip}+G_{\rm transfer}(z))+O(\Delta t^2)$, where the second generator is diagonal with entries $a_m[\cosh(zE)+\eta\sinh(zE)-1]$. Powers converge uniformly near zero, including the first two derivatives. This assertion concerns the heat statistics.

## 5. A falsification of the uncorrected flux test

Dropping $C_T$ from (7) can yield an impossible inequality even if both extra nonnegative terms are dropped. Take a qubit with Hamiltonian $\Omega Y/2$, jumps $\sqrt{g}|0\rangle\langle1|$, $\sqrt b |1\rangle\langle0|$ counted with $+1,-1$, and $(g,b,\Omega)=(6,1,12)$. Let $a=g+b$, $d=g-b$, $m=a^2+2\Omega^2$. In Bloch coordinates the $x,z$ equations are
$\dot x=\Omega z-a x/2,\ \dot z=d-a z-\Omega x$.
The steady coordinates are $x=2\Omega d/m,\ z=ad/m$, $y=0$. The stationary current is $\mu=d\Omega^2/m$. The infinite-horizon centered potential has coefficients
$$
 u_X=a\Omega/m,\qquad u_Z=-a^2/(2m),\qquad u_I=-xu_X-zu_Z.
$$
Substitution gives $\mathcal L u=\mu I-j$. The centered transient decays exponentially by the two negative-real-part eigenvalues of the displayed drift and the decoupled rate $a/2$ for $y$. Hence in (6) and (7) the horizon-averaged integrands converge to their constant-potential values. Substitution in the second derivative equation yields
$$
 v_\infty=\lim_{T\to\infty}\operatorname{Var}J/T=
 [g(1-z)+b(1+z)]/2+g(1-z)(u_I+u_Z)-b(1+z)(u_I-u_Z).
$$
Use eigenvectors $(4,3)/5$ and $(-3,4)/5$ for $\rho$, with eigenvalues $231/337$ and $106/337$. Indeed the Bloch direction is $(24,0,7)/25$, of unit norm, and the Bloch length is $125/337$. Directly
$$
 p=375109200/254293123,\quad
 \lim C_T/T=-70560/113569,\quad \mu=720/337 .
$$
The corrected bound on the rate is about $1.55639$, the variance rate $92704752/38272753\simeq2.42221$, and the invalid uncorrected prediction $\mu^2/p=108659376/35114389\simeq3.09444$. Strictness persists at large finite horizons. This tests the particular flux approximation, not all possible thermodynamic bounds.

**Scope.** The argument covers general finite sequences with bounded second-moment operators, the stated reservoir limits and continuous records with a bounded enlarged generator. For more general reservoirs one needs a convergent output construction, an appropriate reversal and domain controls. A reduced master equation with arbitrary memory alone does not specify the record. No universal heat-only inequality for all such equations is claimed.


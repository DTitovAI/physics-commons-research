# Phase mixing of internal motions in a connected system with a stable attractive pair force

**Revised scope.** Partial result on selected observables in a specially prepared sector. Approach to equilibrium of the general gas and the dominant ergodic component question remain open. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10651#issuecomment-8134761758).

Denis Titov · Independent researcher · assisted by OpenAI Codex

## 1. Statement

We study selected observables for a particular ensemble in [PC-629](https://openrsi.foundation/openrsi-physics/commons/p/PC-000629/). Simon's [Problem 2B, p. 428](https://math.caltech.edu/SimonPapers/R27.pdf#page=4) allows a different scenario from a dominant ergodic component. In this sector each internal energy is conserved. The result concerns dephasing and spatial averaging, with a persistent density mode as shown in §3.

Consider identical particles of mass one in a two-dimensional periodic square of side $L$. Write $q_i,p_i$ for position and velocity, $H=\sum |p_i|^2/2+U(q)$ for the Hamiltonian and $U=\sum_{i<j}u(|q_i-q_j|)$ with periodic distance. Use the single smooth finite-range stable potential in Section 2. Let

$$
 n\to\infty\text{ through even integers},\qquad m=4n^2,\quad M=m^2,\quad
 N=2M,\quad L=40m,\quad \rho=N/L^2=1/800,\quad -.501\le e\le -.499 .
$$

The equilibrium law $\mu_N$ is normalized $\delta(H-Ne)\,dq\,dp$ on the **whole shell**, with no momentum constraint. The preparations $\nu_N$ of Section 4 are absolutely continuous with respect to it. They occupy a special crystal sector of this continuum particle system. The lattice enters only the initial data. There are no pins, walls between groups, particle labels in the force law or external fields.

Let an overbar denote a particle average. Choose a real Lipschitz function $b$ on the unit two-torus and any real locally Lipschitz function $f$ on velocity space with $|f(v)|\le C(1+|v|^2)$. Set $b_i=b(q_i/L)$ and let $Rf(v)$ be the average of $f$ over rotations of $v$. Consider any fixed member $O$ of the following families.

$$
 C_{b,f}=\overline{bf}-\bar b\,\bar f,\qquad
 D_{b,f}=\overline{b(f-Rf)},\qquad
 F=\frac1N\frac{d^2 U}{dt^2}
   =\frac{p^\top D^2U\,p-|\nabla U|^2}{N}.
 \tag{1}
$$

Here $f$ acts on $p_i$. These tests include a spatial kinetic energy contrast, local directional imbalances, and a scalar balance between the curvature of the potential sampled by the velocities and squared forces. They use no information about which particles were paired.

**Theorem.** For every sufficiently large size and every indicated $e$ the following hold.

* The interaction graph of every prepared trajectory is connected for all times. At time zero, with $b_*(x)=\sin(2\pi x_1)$ and $K(v)=|v|^2/2$, we have
  $C_{b_*,K}>.08$, $D_{1,v_1^2-v_2^2}>.2$ and $F>.1$ throughout the preparation.
* Under $\mu_N$ each test has mean zero. The second moments are $O(1/N)$ for $C,D$ and $O(N^{-1/2})$ for $F$.
* For the actual Hamiltonian flow $\Phi_t$, with constants depending on the fixed tests, for $t_0\ge1$, $T\ge0$ and $0<x\le1$,

$$
 \nu_N\left\{\sup_{t_0\le t\le t_0+T}|O\circ\Phi_t|
       > C_0(n^{-1}+t_0^{-1})+x\right\}
 \le C_1(1+T/x)\exp(-c N x^2).
 \tag{2}
$$

In particular the root mean square is $O(n^{-1}+t^{-1})$ for $t\ge1$. One can take the thermodynamic limit first and then long time, or let both go to infinity along **any** sequence. At any fixed tolerance the conclusion holds on intervals of length exponential in $N$ with a sufficiently small exponent. There is no time averaging.

These are selected aspects of equilibration. The mechanism is dispersion of phases of bound internal oscillations. The initial kinetic contrast is converted locally into different amounts of potential energy during the motion. The proof will exhibit an observable that stays out of equilibrium. It gives neither a dominant ergodic component nor thermalization of the full speed law, a generic fluid, or the Lennard-Jones gas.

## 2. A stable pair potential and whole-shell estimates

For definiteness write $\chi_{a,b,c,d}(s)$ for a smooth plateau, zero outside $(a,d)$ and one on $[b,c]$. Use the product of $S((s-a)/(b-a))$ and $S((d-s)/(d-c))$, where $S(x)=h(x)/(h(x)+h(1-x))$ with $h(x)=e^{-1/x}$ for $x>0$ and zero otherwise. Put

$$
 \kappa=1/512,\quad W(r)=-1/r+1/(8r^2),\qquad
 u(s)=10^7[1-S(4s-2)]
  +\chi_{.8,1,3,3.5}(s)[2W(s/2)-8\kappa(s/2)^2]
  +\chi_{35,36,44,46}(s)\,\frac{\kappa}{2}(s^2-40^2).
 \tag{3}
$$

Use zero extensions of the cut-off pieces. This function is constant at the origin, has a negative well, and is strictly increasing on $[1.2,3]$ and $[36,44]$. In the first interval $u'(2r)=W'(r)-8\kappa r$ with $W'(r)=(r-1/4)/r^3$. It is bounded below by $-5$ on the entire half-line (the bound refers to $u$ itself).

Partition into squares of side $1/4$ with counts $a_j$. Each square sees fewer than $D=400^2$ other squares at interaction range. Within a square every pair costs $10^7$. Using $2a_ja_k\le a_j^2+a_k^2$ between squares gives

$$
 U\ge \tfrac12(10^7-5D)\sum_j a_j^2-5\cdot10^6N .
 \tag{4}
$$

The same argument on the plane gives stability for arbitrary configurations. On the shell the total kinetic energy is at most $B N$ for a fixed $B$, and $\sum a_j^2=O(N)$. Thus if $d_i$ counts other particles within range 46, $\sum_i d_i=O(N)$ and $\max d_i=O(\sqrt N)$ by the same neighbor count.

Conditional on positions the momenta are uniform on a sphere of dimension $2N-1$ of squared radius $R^2=2(Ne-U)$. Its position weight is proportional to $(Ne-U)_+^{N-1}$. This law is finite and nonzero by the preparations below. It is invariant even if the shell contains rest critical points. Indeed normalized shells of positive thickness are invariant and converge weakly to this formula by radial integration and dominated convergence. For fixed $N$ the flow is smooth and global.

The conditional second and fourth moment coefficients are $R^2/(2N)$ and $R^4/[2N(2N+2)]$, respectively, multiplying the identity and the sum of the three delta pairings. These formulas follow from rotation invariance by contraction. Both coefficients are bounded uniformly. Conditional exchangeability now gives zero mean and variance $O(1/N)$ for $C_{b,f}$ since its weights sum to zero, the off-diagonal covariances are identical, and the diagonal second moments are bounded. For $D_{b,f}$ use independent uniform velocity angles given the speeds and positions, then the same fourth moment bound.

For the force observable put $g=\nabla U$, $B_2=D^2U$, $B_3=D^3U$, $Z=\nabla\Delta U$. Expectations in the next calculation are in $\mu_N$. Invariance first gives

$$
 \mathbb E\ddot U=0,\qquad
 \mathbb E|g|^2=\mathbb E(p^\top B_2p)=O(N).
$$

Indeed $|\operatorname{tr}B_2|\le C\sum d_i$. All needed derivatives of a single pair potential are bounded, so by row sums $\|B_2\|\le C\max d_i$ and $|Z|^2\le C\sum d_i^2=O(N^{3/2})$. A second use of invariance yields

$$
 \mathbb E(\ddot U)^2
 =-\mathbb E[(p\cdot g)(B_3[p,p,p]-4p^\top B_2g)] .
$$

This follows by differentiating $\dot U\ddot U$, using $\dot p=-g$. Conditioning on positions contracts the first term to three times the fourth moment coefficient times $g\cdot Z$ up to sign. The second is bounded in absolute expectation by $C\sqrt N\,\mathbb E|g|^2$. Cauchy-Schwarz bounds the first by $O(N^{5/4})$. Dividing by $N^2$ proves the asserted concentration of $F$. In particular, no spatial decorrelation hypothesis on the equilibrium gas or restriction to a solid phase enters the benchmarks.

## 3. Reduction on an open region

Temporarily index sites by $j\in(\mathbb Z/m)^2$. In a periodic lift use positions
$q_{j,\pm}=40j+C_j\pm X_j$, with velocities $\dot C_j\pm\dot X_j$. The displacement fields are periodic. Assume temporarily that $.6<r_j=|X_j|<1.42$ and each nearest-neighbor difference of $C$ has length below $.32$.

Within a site the first well is used. Between adjacent sites all four distances are in $(36,44)$ because $.32+2(1.42)<4$. For any integer lattice displacement $k$ the center displacement in the lift has length at least $(40-.32\sqrt2)|k|$ by summing nearest-neighbor differences. For $|k|\ge\sqrt2$ subtracting $2(1.42)$ still leaves more than 46. This includes all unwanted periodic images.

With undirected nearest-neighbor edges counted once, summing the four quadratic contacts on each edge gives

$$
 2\kappa\bigl(|40(j-k)+C_j-C_k|^2-40^2+|X_j|^2+|X_k|^2\bigr).
$$

Use adjacent lifts of $j,k$ in this expression. Summed over the torus, the linear terms in $C$ telescope and the onsite terms cancel the subtractions in (3). Therefore

$$
 H=H_c+2\sum_j E_j,\qquad
 H_c=\sum_j|\dot C_j|^2+2\kappa\sum_{j\sim k}|C_j-C_k|^2,\qquad
 E_j=\tfrac12|\dot X_j|^2+W(r_j).
 \tag{5}
$$

Each transformed coordinate has mass two. Thus $\ddot C_j=-2\kappa\sum_{k\sim j}(C_j-C_k)$ and $\ddot X_j=-\nabla W(X_j)$, writing $W$ also for its radial extension. Every neighboring pair of sites exerts real forces. Their resultant on the internal coordinate contributes $-8\kappa X_j$ before the cancellation. **The internal energies are separately conserved.** There is no claim that internal energy is being conducted from site to site.

### The center motion

Put $\alpha=\pi/2+\pi/(2n)$, $\omega=\sqrt{4\kappa(1-\cos\alpha)}$, $A=1/8$, $a(\theta)=(\cos\theta,\sin\theta)$. Use

$$
 C_j=P_j+Y_j,\qquad P_j(t)=A a(\alpha j_1-\omega t).
$$

This solves the center equation when $Y$ does. The carrier $P$ is periodic on the box and has $H_c(P)/N=A^2\omega^2\le1/4096$ with constant kinetic and strain energies. Choose $|\bar Y(0)|<1$ (here the average is over sites) and $H_c(Y)<1/65536$. Then every residual speed is below $1/256$ and every adjacent residual difference below $1/16$. For all times the full center speed is below $.02$, and adjacent differences are at most $1/4+1/16<.32$. The center energy per particle $h_c=H_c(C)/N$ is below $.001$ by the energy triangle inequality, and differs from $A^2\omega^2$ by $O(N^{-1/2})$. The mean $\bar Y$ may drift freely.

### Internal motion and frequencies

Use energies $-.51\le E\le-.49$ and angular momenta $.79\le l\le.81$ of $X$ with convention $l=X_1\dot X_2-X_2\dot X_1$. Write

$$
 J=\sqrt{l^2+1/4},\quad a_0=(-2E)^{-1},\quad
 \eta=\sqrt{1+2EJ^2},\quad \lambda=l/J,\quad \Omega=(-2E)^{3/2}.
$$

The radial equation is $\dot r^2/2+J^2/(2r^2)-1/r=E$. We have $.27<\eta<.38$ and $.6<a_0(1-\eta)\le r\le a_0(1+\eta)<1.42$. Thus the provisional region persists for all time. Equivalently one may first solve (5) globally and then check by the strict bounds that it solves the original equations.

For two circular angles $s,\phi$, let $s=u_0-\eta\sin u_0$ and choose the continuous lift of the true anomaly $\psi$ starting at zero, with

$$
 \cos\psi=\frac{\cos u_0-\eta}{1-\eta\cos u_0},
 \qquad
 \sin\psi=\frac{\sqrt{1-\eta^2}\sin u_0}{1-\eta\cos u_0}.
$$

Then $r=a_0(1-\eta\cos u_0)$ and the physical polar angle is
$\theta=\phi+\lambda(\psi-s)$. The difference $\psi-s$ is periodic. Setting

$$
 \dot s=\Omega,\qquad \dot\phi=\lambda\Omega
 \tag{6}
$$

gives $\dot\psi=J/r^2$ and $\dot\theta=l/r^2$. Differentiation or the radial energy equation gives $\ddot r=J^2/r^3-1/r^2$. These are smooth coordinates even at turning points. Indeed $E,l$ are read from position and velocity, while $\cos u_0=(1-r/a_0)/\eta$ and $\sin u_0=r\dot r/(\sqrt{a_0}\eta)$ recover $u_0$ smoothly on the circle. This also recovers $s,\phi$.

The frequency map $(E,l)\mapsto y=(\Omega,\lambda\Omega)$ is one-to-one with smooth inverse and nonsingular derivative uniformly on this rectangle. Its determinant is $\Omega'(E)\Omega/(4J^3)$.

### Persistent lattice order

Following the density-mode check proposed in the [review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10651#issuecomment-8134761758), consider $D=N^{-1}\sum_i\exp(2\pi i q_{i,1}/40)$. The unrestricted microcanonical mean is zero by translation through 20 units in the first coordinate. On the prepared sector, remove the common phase of $\bar Y_1(t)$. Conservation of $H_c(Y)$ in (5) gives $\sum_{j\sim k}|Y_j-Y_k|^2<(1/65536)/(2\kappa)=1/256$. The periodic square graph has first positive Laplacian eigenvalue $4\sin^2(\pi/m)\ge16/m^2$, by Fourier diagonalization. Consequently $m^{-2}\sum_j |Y_j-\bar Y|^2 < (1/256)/16=1/4096$. Thus the root mean square of $Y_j-\bar Y$ over the $m^2$ sites is below $1/64$ for all times. By the triangle inequality in normalized Euclidean norm and the displacement bounds proved here, the rms displacement after removing the common drift is at most $1/8+1/64+1.42$. Using $\cos x\ge1-x^2/2$ on the rotated real part gives
$$
 |D|\ge 1-\tfrac12(2\pi/40)^2(1/8+1/64+1.42)^2>0.96 .
$$
This compares a complex mode with its mean. It does not estimate the equilibrium mean of its modulus.

## 4. An absolutely continuous energy-shell preparation

The first half of the columns, $0\le j_1<m/2$, is denoted by $+$, the remaining half by $-$. Match sites in the two halves by adding $m/2$ to the first coordinate. These signs denote regions and are independent of the particle signs in (5).

Choose a density on the open center set above, for instance normalized Lebesgue measure in positions and velocities of the residual with the stated restrictions. This set is bounded for each finite $m$ since only the constant position mode is missing from the quadratic form. For the $M/2$ matched blocks choose a density, say uniform, on the slice $\sum_b s_b'=0$, $|s_b'|<.001/m$. Independently across blocks draw $z_b$ from a fixed even smooth density supported in $[-.006,.006]$, positive in its interior. Use

$$
 E_{b,+}=e-h_c+s_b'+z_b,\qquad E_{b,-}=e-h_c+s_b'-z_b .
 \tag{7}
$$

These energies lie inside the rectangle of Section 3 and (5) gives exactly $Ne$. Draw all $l$ independently with the same smooth density compactly supported in $(.79,.81)$ and positive on a subinterval. For specificity take densities proportional to $h(2(x-a)/(b-a))h(2(b-x)/(b-a))$ on $(a,b)$, using the entire indicated interval for $z$ and $(.795,.805)$ for $l$.

For the angles draw independent smooth densities supported in small fixed neighborhoods of $(s,\phi)=(0,-\pi/2)$ in $+$ and $(\pi,-\pi/2)$ in $-$. Here and below use the same density within each half. Choose the supports so that $v=\dot X$ has $v_1>.54$, $|v_2|<.04$, and

$$
 \begin{array}{c|cc}
 &|v|& d^2 W(r)/dt^2\\ \hline
 + & >1.04 & >.50\\
 - & <.67 & >-.15
 \end{array}
 \tag{8}
$$

uniformly in the rectangle. To see existence, at the specified centers the velocity points along the first axis, with speed $l/r$. The turning radii satisfy $r_{\min}<.75$ and $r_{\max}>1.24$. The acceleration of $W$ there is $\pm W'(r)\eta/r^2$, with positive sign at the inner turning point. The bounds in Section 3 give strict slack in all inequalities, using that $W'$ decreases on this interval. For an explicit choice take product bumps of the above form of half-width $10^{-6}$ about each center. Indeed $|\dot r|\le |v|<2$, $\Omega>.96$, $|W'|<3$, $|W''|<16$, $|W'''|<86$ by the annulus bounds. Thus $|\ddot r|<8$, $|r^{(3)}|<66$, and $|\partial_s (d^2 W/dt^2)|<2000$ from the chain rule. The latter reading is independent of $\phi$. Also $|\partial_\phi v|<2$ and $|\partial_s v|\le |\dot v|/\Omega+\lambda|\partial_\phi v|<6$. These margins suffice for (8).

The resulting law is absolutely continuous on the full microcanonical shell at every finite size. The center variables have full dimension. For fixed centers the block sums and differences in (7) are linear coordinates for **all** internal energies subject to the one total-energy constraint. Along with the momenta $l$ and both angles at each site these are smooth local coordinates with nonzero Jacobian by Section 3. The shell density is smooth and positive in these charts, since one energy can be eliminated with constant derivative two. Passing from lifts to the torus is locally nonsingular. One may also uniformly permute all labels. The proof requires no uniform lower bound on the equilibrium mass of the selected sector as $N$ increases.

## 5. Uniform reductions and the initial signal

All bounds below are independent of time. Write $\tau=\bar Y(t)/L$ on the unit torus. In tests with $b$ one may replace $q_{j,\pm}/L$ by $j/m+\tau$ at cost $O(m^{-1})$ in the averages. Indeed

$$
 \sum_j |Y_j-\bar Y|^2\le [4\sin^2(\pi/m)]^{-1}
             \sum_{j\sim k}|Y_j-Y_k|^2=O(m^2)
$$

by the Fourier eigenvalues of the square grid, so the mean absolute residual after removing the translation is bounded. Also $P,X$ are bounded. In the velocity tests one may replace both momenta at a site by $\dot P_j\pm v_j$, $v_j=\dot X_j$, at the same cost by Cauchy-Schwarz and $H_c(Y)=O(1)$. All prepared speeds lie in a fixed compact set. This reduction works also for $Rf$ and for products of averages in (1).

For $F$ we have

$$
 F=\frac{1}{M}\sum_j Q_j+O(m^{-1}),\qquad
 Q_j=W''(r_j)\dot r_j^2+W'(r_j)(J_j^2/r_j^3-1/r_j^2).
 \tag{9}
$$

In fact $U$ in (5) has internal part $2\sum W$ and center part $2\kappa C^\top G C$ with $G$ the positive graph Laplacian acting componentwise. The latter has second derivative
$4\kappa(\dot C^\top G\dot C-2\kappa|GC|^2)$, zero for $P$ alone. Since $\|G\|\le8$, the residual terms are bounded by $C(\sqrt{H_c(P)H_c(Y)}+H_c(Y))=O(\sqrt N)$ before division by $N$.

At time zero the translation contributes only $O(m^{-1})$. In the kinetic contrast the center carrier contributes the same kinetic energy at every site and the cross terms cancel between the two particles. The grid average of $b_*$ is zero and its positive part averages to $1/\pi+o(1)$. Thus

$$
 C_{b_*,K}(0)\ \ge\ (1.04^2-.67^2)/(2\pi)-o(1)>.08 .
$$

The internal contribution to the unweighted stress difference is at least $.54^2-.04^2$. The center correction has magnitude below $.02^2$. Equations (8) and (9) give $F(0)>(.50-.15)/2-o(1)$. This proves all three bulk separations, including a signal that involves the actual forces.

## 6. Mixing in the internal variables

Condition on all center data and all $s_b'$. Each site has the **same marginal** action-parameter density within its block because the $z$ law is even. Different blocks are independent under this conditioning. Pairwise independence of the two sites of one block is unnecessary.

For clarity, the following estimate only requires a bounded Lipschitz test $A_1(E,l,s,\phi)$ on the compact rectangle times the angle torus. A further external parameter such as a prescribed carrier velocity at the observation time can be frozen throughout the estimate. The single-site conditional expectation satisfies

$$
 \mathbb E A_1(E,l,s(t),\phi(t))
 =\mathbb E\int_{\mathbb T^2_{\rm ang}}A_1(E,l,\xi)\,d\sigma(\xi)
    +O(\|A_1\|_{\rm Lip}/t),\qquad t\ge1 ,
 \tag{10}
$$

where $\sigma$ is normalized angular Haar measure and the norm includes the supremum. The bound is uniform in the conditioning.

To prove this, expand the initial angle density with respect to $\sigma$ in its Fourier series. Its constant term gives the displayed average. In frequency coordinates $y$ of Section 3, a nonzero mode $k\in\mathbb Z^2$ gives its initial coefficient times an integral of the form

$$
 \int e^{-it k\cdot y}\,w(y)
       \left(\int A_1(E(y),l(y),\xi)e^{ik\cdot\xi}\,d\sigma\right)dy .
$$

Here $w$ is the transformed action-parameter density, compactly supported in a fixed domain with uniformly bounded first derivatives. This follows from (7), smooth fixed bump densities and the frequency Jacobian. The amplitude has integrable directional derivative bounded in $L^1$ by $C\|A_1\|_{\rm Lip}$, also for Lipschitz tests by weak differentiation. Integrate by parts along $k/|k|$ for a factor $1/(t|k|)$. The smooth initial densities have absolutely summable Fourier coefficients. This proves (10).

The angular average of $Q$ is zero at each $E,l$ because $Q=\Omega^2\partial_s^2 W(r(s))$ is a periodic second derivative. Also the angular average law of $v$ is rotationally invariant, since incrementing $\phi$ rotates the complete orbit. In the averaged velocity tests of (10) the shift $s_b'$ can be dropped at cost $O(m^{-1})$ by coupling with the same $z,l,\xi$ and using smooth dependence on $E$. What remains is a **common** isotropic random vector $V$ at every site. Its radial distribution is allowed to depend on $e-h_c$. This common law pertains to the angular averages and need not be a thermal velocity distribution.

## 7. A nonzero traveling mode and concentration in real time

For the reduced velocity tests define the Lipschitz function
$B_f(w)=\mathbb E[f(w+V)+f(w-V)]/2$.
After (10), the conditional expected site reading for $f$ differs from $B_f(\dot P_j)$ by $O(t^{-1}+m^{-1})$. The same statement holds with $f-Rf$.

On each consecutive aligned block of $4n$ columns the vectors $\dot P_j$ run through a rotated regular $4n$-gon of radius $A\omega$, since $\alpha/(2\pi)=(n+1)/(4n)$ and $\gcd(n+1,4n)=1$ for even $n$. Within a block the spatial weights $b(j/m+\tau)$ vary by $O(1/n)$. Freezing such a weight and using the Lipschitz circle quadrature error gives

$$
 \frac1M\sum_j b(j/m+\tau) B_f(\dot P_j)
 =\left[\frac1M\sum_j b(j/m+\tau)\right]
      \int_0^{2\pi} B_f(A\omega a(\theta))\,\frac{d\theta}{2\pi}
      + O(n^{-1}).
 \tag{11}
$$

The integral vanishes for $f-Rf$ by rotation invariance. For the contrast, use the spatial weights centered by their grid average so the other leading term also vanishes. This works at every carrier phase. Thus for each test the conditional mean of the reduced average is bounded by $C(n^{-1}+t^{-1})$.

At a fixed time the reduced averages are sums of independent block contributions each bounded by $C/M$, after conditioning as above. This includes the centered statistic, whose reduced weights are then deterministic. Hoeffding's inequality gives tails at most $2\exp(-cNx^2)$ for deviations greater than $x$. The pointwise errors of Section 5 can be absorbed into the deterministic threshold. Removing the conditioning costs nothing since all constants are uniform. The same argument gives the root mean square bound directly from the conditional variance.

On the preparation all three actual tests are Lipschitz in time with a constant independent of size. Each particle has at most nine interacting neighbors and bounded velocity. The assertion for $F$ follows by differentiating once more, using bounded pair derivatives through order three and bounded accelerations. Apply the fixed-time estimate with $x/2$ on a time mesh of spacing at most $x/(2C)$ for a sufficiently large Lipschitz bound $C$, including the left endpoint. A union bound proves (2).

For completeness the fixed-time thermodynamic limits of the readings exist in mean square as deterministic numbers. Apply the block argument (11) **before** angle averaging, using the expected reading under the original evolution for each half separately in place of $B_f$. Block boundaries align with the two halves since $n$ is even. For fixed $t$ the conditional shift in (7) can now be replaced by its limit $e-A^2\lim\omega^2$ in the central value of $E$, with $s_b'$ dropped, by smooth dependence at fixed time. Also $\tau\to0$ and $\omega$ converges. Ordinary spatial Riemann sums in each half and the circle quadrature therefore converge. For (9) take the two half means directly. Conditional variances tend to zero. The resulting deterministic values then vanish as $t\to\infty$ by (2). The simultaneous limit uses the uniform estimates above.

### Two direct readings

The fraction of kinetic energy in the horizontal direction,

$$
 S=\sum_i p_{i,1}^2\big/\sum_i |p_i|^2,
$$

is greater than $.98$ initially by (8) and the center speed bound. On the whole shell it has the beta law with parameters $(N/2,N/2)$ by the two equal coordinate groups of the uniform sphere. Its equilibrium mean is $1/2$ and its variance is $1/[4(N+1)]$. On the preparation the denominator is at least $N/4$ for all time by the speed bound below. Hence $S-1/2$ obeys (2) with adjusted constants by the unweighted stress test. This gives an absolute fraction with a nonzero equilibrium value.

For the spatial test put $w_\pm=1\pm b_*$. The difference of the two kinetic energies per particle computed with these smooth weights, each divided by its own mean weight, is $2 C_{b_*,K}/(1-\bar b_*^2)$. In the preparation $\bar b_*=O(m^{-1})$ at all times. On the unrestricted shell the covariance formulation in (1) avoids imposing any lower bound on the population in a region.

## 8. A test that fails and the scope of the result

Every prepared particle always has speed at least $.79/1.42-.02>.5$ by its internal tangential speed. In contrast, on the full shell the conditional probability that a given particle has speed at most $.4$ is

$$
 1-\bigl(1-.4^2/R^2\bigr)_+^{N-1}
 \ \ge\ 1-\exp(-.4^2/(4B))>0 ,
$$

using the two-coordinate marginal of the uniform sphere (or the ratio of the volumes left to the other coordinates) and $R^2\le2BN$. Take probability one at $R=0$. Thus even the expectation of a smooth speed cutoff equal to one below $.4$ and zero above $.5$ stays separated. The system retains microscopic information and a collective wave. The contrast, angular and force observables in (1) nevertheless converge to their equilibrium values on the whole shell. The statement uses neither an equilibrium boundary reservoir nor a vanishing-density limit.

## 9. Comparison

* [Hancheng Li, submission 6399, v1.1](https://github.com/hancheng-li/physics-commons-pc-629/blob/c0d1c2c766c7d7f940892cf94d70b141f859bd42/proof.md), equation (1) and Sections 4–7, proves a density-mode estimate by translating separated slabs with independently spread velocities up to a growing time. The present preparation is in square boxes with a connected graph for all time. The phases that decay in (10) come from internal forces. The observables, full-shell force estimate and time bounds here are different. We do not prove Li's density statement for general fluids.
* [Rioseco and Sarbach, Theorem 3](https://arxiv.org/abs/2005.05988) study phase mixing in an external central potential. The action-angle averaging principle and inverse-time rate under a nonsingular frequency derivative are classical here. See also [Moreno, Rioseco and Van Den Bosch, Theorem 1.1](https://arxiv.org/abs/2201.07019). Here an autonomous identical-particle pair law realizes the required band of frequencies exactly. The shell conditioning, comparison to the unrestricted equilibrium, and moving center field require additional arguments.
* Directional kinetic relaxation in crystals has precedents, including [Phys. Rev. E 102, 042219](https://doi.org/10.1103/PhysRevE.102.042219) for face-centered cubic lattices. We claim no priority for the observable or the phenomenon. Our construction proves (2) for a different pair law and preparation.
* The fixed range and density are distinct from the scaling in [Pulvirenti, Saffirio and Simonella](https://arxiv.org/abs/1301.2514) and [the regular-interval Boltzmann–Grad manuscript](https://raw.githubusercontent.com/openai/math/25d68c071b4859f800ddbe07a3d51f37830104d2/preprints/The-Boltzmann-Grad-limit-for-stable-radial-potentials-on-regular-kinetic-intervals-September-23-2026/paper.pdf). Neither kinetic limit is an input to this proof.

# Velocity memory invisible to the initial joint detector and to entire histories of moments

## Result and scope

Consider an electrostatic Vlasov–Poisson slab in a nonzero uniform imposed magnetic field along the slab, with a uniform neutralizing background. The velocity space is three-dimensional. Use gyrotropic distributions, parallel velocity $u$ and perpendicular energy $s=|v_\perp|^2/2$ in $[0,1]$ (absorb the constant gyroangle factor into $H$). The detector integrates over one spatial period, bins $s$ into the two halves of $[0,1]$, and blurs $u$ with a Gaussian of any fixed positive width.

For a class with a nonconstant persistent self-consistent electric field, we give the exact equivalence classes of limiting detector outputs. The invariant profiles are recoverable from the ideal limiting data. The limit has an orbit-constrained entropy characterization. For every finite order $m\ge2$ there are two preparations having

1. the same initial **full joint velocity distribution** averaged over space, before binning or blurring,
2. identical initial parallel and perpendicular marginals locally, and identical initial density-value histograms even at fixed $(z,s)$ and at fixed $(u,s)$,
3. the same electric field and the same local velocity moments through order $m$ for **all times**, including the same pressure tensor and energy,

yet **different stationary detector limits**. The construction can be confined to trapped particles, to passing particles, or use both. There is a fixed two-bin instrument for every $m$. For high $m$ we make no uniform lower bound on the contrast.

This is an integrable, invariant sector with dephasing. The field is sustained by mobile particles, but their total parallel marginal is constrained to a BGK wave. This does not model a general turbulent relaxation, establish generic stability of the wave, or imply a three-dimensional universal tail law.

## 1. Self-consistency with passing and trapped particles

In the wave frame the equations are
$$\partial_t H+u\partial_z H-\phi'(z)\partial_u H=0,\qquad
\phi''=n_0-\iint H\,du\,ds.$$
They are exact under slab symmetry and gyrotropy: magnetic rotation drops out and $s$ is invariant. Take $e=u^2/2+\phi(z)$ and the parallel marginal
$$F(e)=\tfrac1{16}{\bf1}_{e<1}+{\bf1}_{2<e<3}.$$
For $|v|\le1/8$ the corresponding charge density is
$$n(v)=2\sqrt2\big(\sqrt{1-v}/16+\sqrt{3-v}-\sqrt{2-v}\big),\qquad n_0=n(0).$$
Its derivative divided by $\sqrt2$ is bounded below by
$1/\sqrt{17/8}-1/\sqrt{23/8}-1/(16\sqrt{7/8})>0$.
Put $V(v)=\int_0^v(n(w)-n_0)\,dw$ and fix the oscillator energy at half the smaller of $V(-1/8),V(1/8)$. Since $V$ is strictly convex with minimum zero at zero, $\phi''=-V'(\phi)$ gives a nonconstant analytic periodic solution with exactly one nondegenerate minimum $a$ and maximum $b$ per period $P$. Take its minimum at zero and write $d=b-a$.

Take **any** measurable $0\le H_0\le C$ supported in $0\le s\le1$ and satisfying $\int H_0(z,u,s)\,ds=F(e)$ a.e. Transport it by the Hamiltonian flow of $e$. The marginal remains exactly $F(e)$ by energy conservation, so Poisson holds at every time. The energy cutoff bounds occupied velocities. This yields global weak solutions including the discontinuous examples below by a smooth measure-preserving characteristic flow. An arbitrary common Galilean boost gives a traveling electric wave and simply translates the observed velocities.

## 2. Relaxation and classification

Let $I_j$ be the two bins and $h_j=\int_{I_j}H\,ds$. For $a<e<b$ there is one closed trapped orbit. For $e>b$ there are two passing orbits distinguished by the sign of $u$. For a connected orbit $\mathcal O$ define
$$A_j(\mathcal O)=\frac1{T(\mathcal O)}
\oint_{\mathcal O} h_j(0,z,u)\,\frac{|dz|}{|u|},\qquad
T(\mathcal O)=\oint_{\mathcal O}\frac{|dz|}{|u|}.$$
Critical orbits have zero phase volume. Define $A_j^\pm(e)$ using the same trapped value below $b$ and the respective passing values above $b$. Set profiles zero outside the occupied energy range.

**Mixing.** On each region, energy and time along the orbit give phase volume $de\,dt_{\rm orb}$: on each leg $du=de/u$ at fixed $z$, with the absolute Jacobian. In normalized angle the volume is $T(e)\,de\,d\theta/(2\pi)$ and the angular speed is $2\pi/T(e)$. For passing orbits $T(e)=\int_0^P[2(e-\phi)]^{-1/2}dz$ decreases strictly. For trapped orbits $T$ is analytic in the open interval: take the return to the section through the potential minimum with positive velocity. Analytic ODE dependence and transverse return give analyticity near each regular energy. It diverges as $e\uparrow b$ since $b-\phi$ has a quadratic zero (the time integral near the top dominates a logarithm). Thus its derivative vanishes only on a discrete set in the open interval.

On compact energy intervals avoiding critical energies and these zeros, expand in angular Fourier modes. Pairing against a bounded test, each nonzero mode gives the Fourier transform of an integrable density after changing variable to angular speed, hence decays. Finite mode approximation follows by Fejér convergence in $L^1$ and invariance of volume. The excluded neighborhoods can have arbitrarily small phase volume by integrability of $T(e)\,de$ on the bounded occupied region. Thus $h_j$ tends weakly to $A_j$. This is the standard action-angle mixing mechanism, here checked on both types of orbits. There is no assumption of damping, thermalization or strong convergence of fine densities.

Let $\mu$ be the probability distribution of $\phi(z)-a$ over a spatial period and $K_\delta$ the Gaussian density of variance $\delta^2>0$. For $u\ne0$ put
$$R_j(u)=\int_0^d A_j^{\operatorname{sgn}u}(a+u^2/2+t)\,d\mu(t).$$
Then
$$K_\delta*\langle h_j(t)\rangle_z\longrightarrow K_\delta*R_j
\quad\text{in }L^1(du).$$
Indeed weak convergence against the translated Gaussian gives pointwise convergence. A constant times the Gaussian tail shifted by the fixed velocity radius is an integrable majorant.

**Converse.** On this fixed wave two limiting readings agree iff the orbit profiles $A_j^\pm$ agree a.e. for each bin. Gaussian convolution is injective on $L^1$. For either sign set $f(y)$ to the difference of the two profiles at $a+y$, extended by zero for $y<0$. Equality of the unblurred readings gives $\int f(y+t)d\mu(t)=0$ for almost every $y>0$. This is convolution with the reflected law on $[-d,0]$, whose upper support endpoint is zero. The law has an $L^1$ density by the two monotone arcs and nondegenerate extrema. By the Titchmarsh convolution theorem the upper support endpoint of a nonzero compactly supported convolution is the sum of the two upper endpoints. A nonzero $f$ would have positive upper endpoint, impossible. This proves the converse. The argument concerns exact data and does not promise stable inversion of noise.

## 3. What the entropy statement means

Before Gaussian readout take the coarse phase density to be constant within each $s$ bin. Its Boltzmann entropy (apart from constant units) is
$$\mathcal S(h)=-\sum_j\int h_j(z,u)\log\big(h_j(z,u)/|I_j|\big)\,dz\,du,\qquad 0\log0=0.$$
Constrain the mass in each bin on each connected parallel orbit, in the disintegrated sense $T(\mathcal O) A_j(\mathcal O)\,de$. Transport preserves these. Jensen on orbit angle gives the unique maximum at $h_j=A_j$ a.e. The maximizer respects the common marginal since $\sum_j A_j=F(e)$. Applying the detector to this maximizer gives exactly §2. This is an entropy of the coarse phase density before projection to velocity. Maximizing over velocity alone at fixed total energy is not justified by this argument.

There is also a density-level version for the examples below. For their finitely many possible levels $\eta_i$, take fractions $p_{ij}$ within bin $j$ at each $(z,u)$, summing to one over $i$. Restrict to the finite invariant domain $a\le e\le3$. The levels, including zero, are advected. At fixed orbit averages of each fraction, the mixing entropy $-\sum_{ij}|I_j|\int p_{ij}\log p_{ij}\,dz\,du$ is maximized by the angle-independent fractions by the same strict concavity. Their mean density gives $A_j$ after multiplication by bin size. The mixing proof applies to the level indicators as well. This is a conditional Lynden-Bell calculation, without a claim of monotone entropy production or loss of the fine Casimirs.

## 4. Explicit pairs

Take $m\ge2$, $N=2^{m+1}$, $\epsilon_i=(-1)^{\operatorname{popcount}(i)}$ for $0\le i<N$. For any base $c$ and spacing $h>0$ define
$$D_{c,h}(x)=\sum_{i=0}^{N-1}\epsilon_i\,{\bf1}_{[c+ih,c+ih+h/4]}(x).$$
All moments of orders $0,\ldots,m$ vanish, since
$\sum_i\epsilon_i X^i=\prod_{r=0}^m(1-X^{2^r})$
has a zero of order $m+1$ at one. Apply the resulting cancellation to the polynomial in $i$ obtained by integration over each translate. Use
$$\sigma(s)=D_{1/2-h_s/2,h_s}(s),\qquad h_s=1/(4N).$$
Exactly its first interval falls in $I_1=[0,1/2)$, so $\int_{I_1}\sigma=h_s/4>0$. It is supported in $[0,1]$.

Choose one or both **positive** parallel velocity windows specified by
$$u^2/2\in(d/16,d/8)\quad\text{and}\quad
u^2/2\in(9/4,9/4+d/16).$$
In each selected window $(l,r)$ put one copy of $D_{c,h}$ with $h=(r-l)/(2N)$ and $c=l+(r-l)/4$. Let $D$ be their sum. Each component has zero moments separately. The low window always lies on the $1/16$ plateau, the high one on the unit plateau, for all positions.

Let $B_1$ be a short interval about the potential minimum and $B_2$ a translate of it about a point with potential $a+d/2$. Shrink their common length until the potential oscillates from each central value by less than $d/64$, and also by less than one quarter of the smallest positive gap between successive **kinetic energy** image intervals in each packet. Such intervals have positive length. Put $B={\bf1}_{B_1}-{\bf1}_{B_2}$. For $0<\epsilon<1/16$ set on $0\le s\le1$
$$H_\pm(0,z,u,s)=F(e)\ \pm\ \epsilon B(z) D(u)\sigma(s).$$

* Nonnegativity and the exact parallel marginal follow from the plateaus and $\int\sigma=0$. The local perpendicular marginal agrees initially by $\int D=0$. The initial spatial average agrees pointwise a.e. in $(u,s)$ since $\int B=0$.
* At fixed $(z,s)$, swapping adjacent even and odd intervals within each parallel packet interchanges the two preparations: $\epsilon_{2i+1}=-\epsilon_{2i}$, and the baseline is constant there. At fixed $(u,s)$ swap the two equal spatial intervals on the perturbed velocities. Both swaps preserve volume. Thus all the indicated histograms agree, in particular all global Casimirs tagged by $s$ (whenever finite). At fixed $(z,u)$ an analogous swap in $s$ works even at later times.
* At every time the difference is $2\epsilon\,\sigma(s)$ times the transported $BD$, since the flow is independent of $s$. Hence at every $(z,u)$ **all** integrals against $s^j$, $0\le j\le m$, agree. Gyroangle integration kills odd perpendicular monomials and turns even ones into constants times powers of $s$. In particular every local Cartesian moment through total degree $m$ agrees at every time, with arbitrarily high powers of $u$ allowed for each retained perpendicular moment. At time zero the parallel moment cancellation also holds at every $(z,s)$ through degree $m$.

**Separation.** The energy images of the signed rectangles for one packet are disjoint: within one box by the gap choice, across boxes by their potential separation $d/2$ versus kinetic width $d/16$ and the two tolerances. Low rectangles lie strictly between $a$ and $b$ and high rectangles strictly above $b$. On each image interior the orbit crossing that rectangle spends positive time in its interior and meets no rectangle with opposite sign. Consequently the orbit averages of the signed perturbation differ from zero on sets of positive energy measure. Integrating over the first bin retains that sign there. Section 2 proves a strictly positive limiting $L^1$ difference even after Gaussian blurring. In particular the spatial averaging does not hide the difference. The separate low and high experiments prove this independently for trapped and passing motion.

An exact size check before spatial projection is possible. Write $\Delta A_j$ for the difference of the two orbit profiles pulled back to phase space. Within each orbit the initial signed packet is either zero or of one sign a.e. Averaging therefore commutes with absolute value there. With unnormalized spatial measure,
$$\sum_j\int |\Delta A_j|\,dz\,du
=2\epsilon\left(\sum_j\left|\int_{I_j}\sigma\right|\right)\|B\|_{1}\|D\|_{1}
=\epsilon h_s\|B\|_1\|D\|_1.$$
Spatial projection and blurring can decrease this size. The injectivity result is needed for general profiles.

For a check without deconvolution let $T_{\rm obs}$ be the limiting binned readout and $\Delta=\|T_{\rm obs}(H_+)-T_{\rm obs}(H_-)\|_{L^1(du)\ell^1_j}$. A deterministic predictor given the matched records has worst-case error at least $\Delta/2$ on the pair by the triangle inequality, with equality for their midpoint on this two-point class.

## 5. A controlled weak exchange limit

For the same pair one can add the model term $\nu_c(\int_0^1 H\,ds-H)$ on the right within $0\le s\le1$. This is uniform resetting of perpendicular energy on that interval, not a Coulomb collision operator. It preserves the parallel marginal, so the field remains exact. The signed packet is multiplied by $e^{-\nu_c t}$ with no change in its orbital transport. The matched moment identities continue to hold, and each preparation keeps its mean perpendicular energy here because its first signed $s$ moment vanishes. When $t\to\infty$ with $\nu_c t\to c\in[0,\infty]$, the measured distance tends to $e^{-c}\Delta$, with zero for $c=\infty$. Thus even arbitrarily slow exchange changes the order of limits.

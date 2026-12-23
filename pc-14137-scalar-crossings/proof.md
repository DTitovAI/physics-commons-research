# What a freely shaped early dark energy potential can hide

## 1. Result and scope

Consider one minimally coupled canonical scalar in flat expanding FRW with otherwise specified species. Use the background, scalar linear CMB and matter perturbations, on a **finite** observing interval. Other cosmological parameters and perturbation initial conditions can first be held fixed. A degeneracy at fixed nuisances persists if they are allowed to vary.

The following distinction matters for reconstruction.

* Exact subtraction from a continuously resolved expansion history and differentiation determine the potential on the orbit up to field conventions. Coarse integral constraints on motion and on potential energy survive without differentiating noisy data.
* In a transverse part of the orbit, changing the shape costs at most a constant times the field-space **area** of the perturbation in the outgoing background and linear transfer. The constant is independent of the slope and curvature inside the edit. This includes metric feedback. It allows a change of the minimum to any prescribed finite even order, or loss of any resolved interval of uniformly small slope on a nearly frozen rolling segment.
* For any fixed finite vector of smooth observations as specified below, at a relatively open dense set of freely varying wells, **exactly the same vector** can be obtained with any of these minimum orders. Even at exceptional points, the predictions can be approximated arbitrarily well. No assumption of full row rank of the observations is necessary.

The observational statements concern structural identifiability, not a measured confidence level. They use finite bands of positive wavenumbers, regular matter and radiative transfer, and finitely many traversals with nonzero speed at the edited minimum. There is no estimate uniform to infinite time, through a turn inside an edit, or for probes directly sampling potential derivatives. Section 6 specifies what data can test and what is conditional on the shape restriction.

## 2. Positive constraints

Write $q=\dot\phi$, $E=q^2/2+V$, $M$ for the reduced Planck mass, $H=\dot a/a$, $N=\log a$ and use cosmic time. Densities and pressure with subscript $b$ include all nonscalar species. For fixed matter model,

$$
 E=3M^2 H^2-\rho_b,\quad q^2=-E_N/3,\quad V=E+E_N/6,\quad
 \phi_N=q/H,\quad \dot q=-3Hq-V_\phi .
$$

Thus $E_N\le0$, and $E_N\ge-6E$ if $V\ge0$. Choose the initial rolling sign and integrate. At an ordinary rest point the acceleration fixes the reversal, and repeated field values must give a single smooth potential. On each rolling arc conservation implies the field equation by dividing by $q$. Check the field equation at rest and require a common smooth extension. These conditions with the other background equations also suffice for realization. Exact stationary data $q=V_\phi=0$ cannot spontaneously unfreeze by uniqueness. These background facts and the distinction from cycle averages are already present in [Commons #3212](https://github.com/OpenRSI-Foundation/physics-commons/issues/3212).

For any smooth nonnegative unit-integral window $w(N)$ vanishing at the ends,

$$
 \int w V\,dN=\int(w-w_N/6)E\,dN,\qquad
 \int w q^2\,dN=\tfrac13\int w_N E\,dN .
$$

For sup error $\epsilon$ in reconstructed $E$ the uncertainties are bounded by $\epsilon\|w-w_N/6\|_1$ and $\epsilon\|w_N\|_1/3$. The total field travel on $[N_1,N_2]$ is bounded by
$\sqrt{[E(N_1)-E(N_2)]\int H^{-2}dN/3}$. Nearly constant scalar energy therefore constrains motion. Also
$\int a^3 V_\phi\,dt=-[a^3 q]$. With one force sign this bounds the weighted absolute slope by endpoint speeds, hence bounds the weighted time fraction above any slope threshold after division by that threshold and by $\int a^3dt$. Neither an observed small displacement nor a small average force alone gives a uniform flat plateau of a given width.

## 3. Crossing estimate including linear perturbations

Assume standard gravity and scalar Fourier modes with $0<k_0\le k\le k_1<\infty$. Fix synchronous gauge, for instance using comoving cold matter and a fixed residual spatial convention. Use metric variables $h,\eta$ of [Ma and Bertschinger, (21a,b)](https://arxiv.org/abs/astro-ph/9506072) and $\psi=\delta\phi$. Their time variable is conformal, here dots are cosmic. The equations needed are

$$
 \dot H=-(\rho_b+p_b+q^2)/(2M^2),\qquad
 \ddot\psi+3H\dot\psi+(k^2/a^2+V_{\phi\phi})\psi=-q\dot h/2 .
$$

The curvature term precludes simply replacing a potential by a nearby one in the original equations with a uniform derivative bound. On a rolling interval take

$$
 Q=\psi/q,\qquad D=q\dot\psi-\dot q\psi .
$$

Differentiate the background field equation to obtain
$\ddot q=-3H\dot q-(3\dot H+V_{\phi\phi})q$. Subtraction gives exactly

$$
 \dot Q=D/q^2,\qquad
 \dot D=-3HD+(3\dot H-k^2/a^2)q^2Q-q^2\dot h/2.
$$

The scalar density perturbation is $q\dot\psi+V_\phi\psi=D-3Hq^2Q$ and the scalar momentum factor is $q\psi=q^2Q$. The constraints give

$$
 \dot h=\frac{2k^2\eta}{a^2 H}+
 \frac{\delta\rho_b+D-3Hq^2Q}{M^2 H},\qquad
 \dot\eta=\frac{a\sum_{j\ne\phi}(\rho_j+p_j)\theta_j/k^2+q^2 Q}{2M^2}.
$$

Here $\theta$ is conformal velocity divergence. In particular the scalar contributes $(\rho_\phi+p_\phi)\theta_\phi=k^2 q\psi/a$. These first-order constraints with conserved species propagate the scalar metric equations by the Einstein identities for nonzero $k$ and $H$. No separate measurement of instantaneous scalar pressure is inserted.

Assume the remaining background and perturbation equations are regular first-order evolution on a neighborhood of the reference solution, locally Lipschitz with uniform bounds there, using these metric derivatives and ordinary background quantities. For the differentiable result take continuously differentiable coefficients. For example, ideal radiation obeys $\dot\delta_r=-4\theta_r/(3a)-2\dot h/3$, $\dot\theta_r=k^2\delta_r/(4a)$, and cold matter obeys $\dot\delta_c=-\dot h/2$. Photon temperature and polarization transport may be kept in the state. In synchronous gauge the redshift source uses $\dot h,\dot\eta$, with streaming by multiplication by $-ik\mu/a$ and collisions using bounded angular moments and regular opacity. On a compact time and $k$ band these are bounded operators on angular brightness functions for the linear Thomson system with ordinary baryon evolution. Fixed regular multipole closures also fit. Propagating the brightness avoids differentiating a visibility source by parts. Assume regular recombination and initial data common before the edit. Initial conditions that themselves probe the changed shape need a separate test.

Let $I$ be a closed field interval traversed on a branch with $|q|\ge m>0$. Edits agree with the original potential near its ends. Inside use $x=\phi$ as clock, so

$$
 q=\sigma\sqrt{2(E-V(x))},\qquad
 t_x=1/q,\quad a_x=aH/q,\quad E_x=-3Hq,\qquad
 H=\sqrt{(E+\rho_b)/(3M^2)} .
$$

Divide the other time equations by $q$. In the combined state $X$ (including $Q,D$) the right side $f(X,V(x),x)$ now uses only the **value** of $V$. On a tube with $|q|\ge m/2$, $a,H$ positive and separated from zero and all other variables regular, take Lipschitz constants $L,C$ in $X,V$. Orient the integration from entry to exit. Gronwall gives, also at intermediate field values,

$$
 \|\Delta X_{\rm out}\|\le e^{L|I|}
 \left(\|\Delta X_{\rm in}\|+C\int_I|\Delta V|\,dx\right). \tag{1}
$$

Choose the sup change small enough for the algebraic square root margin and then the entry and area errors small enough for the state tube. A first-exit argument justifies using those very constants. Steep derivatives need no margin. At the common endpoints recover $\psi=qQ$ and $\dot\psi=D/q+\dot q Q$, with the **unchanged** potential slope there.

Allow finitely many complete crossings of the same interval in either direction separated by unchanged portions. In the latter use the original time equations, including at turns. The entry event at a fixed field value is transverse, so its time and incoming state depend smoothly on the previous exit. Use the same argument for final observations at fixed $a$ since $H>0$. Choose the interval away from starting and ending values, turning values and any point observations requiring the original field variables. A finite composition proves (1) with a new constant for the final transfer and matching initial conditions. It also covers a finite union of such edits. It does **not** divide by the speed at any turn.

Background histories $H(a)$ on crossings are controlled as well. On the common field chart $a(x)$ has derivative bounded away from zero in magnitude, so inverses at fixed $a$ differ by $O(\|\Delta V\|_1)$. The derivatives of $E,a$ and the other background states in this chart are uniformly bounded. Near the interfaces one can extend the charts a little into the unchanged arcs. Integrated distance and growth readouts with regular kernels may be carried as extra states.

In particular one can observe finite lists of temperature, polarization and matter transfer functions at the end, or their powers and cross powers integrated over the compact band with a fixed finite primordial weight. Products are locally Lipschitz on bounded sets. For instance for $C_\ell^{AB}=4\pi\int \Delta_\ell^A\overline{\Delta_\ell^B}\,d\mathcal P$, use the sum of the two sup transfer differences times the respective other sup norms and $4\pi\int d\mathcal P$. All constants above are uniform on the band. Extending continuity to unbounded spectra requires a uniform tail estimate or domination. None is assumed here.

## 4. Changing dilution physics and apparent flatness

Suppose an isolated minimum at zero is crossed transversely as above, with $V(0)=v$, strictly signed derivative on either side in the cell, and $V(x)-v\sim c x^{2m}$ for $c>0$, $m$ a positive integer. Fix any positive integer $p$. For sufficiently small $r$, use in the center

$$
 B_r(x)=v+c_r(x/r)^{2p},\qquad
 c_r=\tfrac12\min(V(r/2)-v,V(-r/2)-v).
$$

Put $V_r=B_r+\chi(|x|/r)(V-B_r)$ with a smooth nondecreasing cutoff from 0 up to radius $1/2$ to 1 from radius 1 onwards. This expression uses $\chi=0$ in the inner half. In the transition, $V>B_r$, so both radial derivatives remain positive for positive radius. The order is now $2p$. The sup error is $O(r^{2m})$ and the area is $O(r^{2m+1})$. Thus (1) bounds the full outgoing difference by $O(r^{2m+1})$ for any fixed finite itinerary. All changes are on the visited orbit. The well may have unbounded higher derivatives across the family. The argument with just $o(1)$ sup error works for strictly monotone flat-bottomed smooth wells with an isolated minimum too.

At sufficiently small amplitudes in a rapid oscillation regime for a pure power, the conservative virial identity gives $\langle q^2\rangle=2p\langle V-v\rangle$. Averaging the energy equation then gives $w_{\rm osc}=(p-1)/(p+1)$ for energy above the floor and leading logarithmic dilution $-6p/(p+1)$ per e-fold. This approximation needs a period short compared with expansion and slow drift over a period. It need not describe any given late universe, especially with a nonzero floor or decreasing frequency. At finite amplitude one instead probes the well at that amplitude. For example the conservative action $J(E)=2\int_{x_-}^{x_+}\sqrt{2(E-V)}\,dx$ gives $\langle q^2\rangle=J/J_E$ by a period integral. The observation of an effective slope of dilution does not select the limiting power without an extrapolation assumption. One may take both competing powers above four if rapid decay relative to radiation is required in the oscillatory approximation.

For an early, nearly frozen **rolling** segment choose a compact edited subinterval with $|q|$ bounded below, however small, throughout every visit, and $|V_\phi|\ge b>0$ of one sign. Keep turns and the initial state outside. Divide into equal cells of width $r$. On each replace $V(x)$ by $V(T(x))$ where $T$ equals the identity near each edge and maps that cell increasingly onto itself. In unit cell coordinates prescribe derivative

$$
 1-\alpha(u)+A\lambda^{-1}\gamma((u-1/2)/\lambda),\qquad
 0\le\alpha\le1/2,\quad A=\int_0^1\alpha>0 .
$$

Use smooth compactly supported bumps in the interior for $\alpha$ and in $(-1/4,1/4)$ for $\gamma\ge0$ of integral one and positive at zero. The derivative integrates to one. Choose $\lambda\downarrow0$. Each cell has an arbitrarily steep point, so no interval longer than $2r$ there can obey a fixed uniform upper slope bound. No extra extrema appear. The sup error is at most $r\sup|V_\phi|$, and the area on the entire edited interval is $O(r)$. Thus such fine steep structure can escape the linear and background probes even when the derivative in the original equations is very large. The allowed scale can be extremely small for slow roll. This is a limitation on **pointwise** claims. The finite-window constraints in Section 2 still apply. The construction does not alter the exact starting force at a rest point.

## 5. Exact ambiguity for finitely many readings

Here is a strengthening that does not identify near equality with equality. Fix the other inputs and an interior editable interval $I$ about the minimum, away from all turns, with the same finite transverse itinerary. Consider smooth single wells equal to the reference near and outside the endpoints, with fixed minimum location and height and strictly signed slopes away from zero inside. Allow every finite even order. Take the relative **uniform** topology within this family and the open margins in Section 3. Let $F$ be a fixed vector of $d<\infty$ smooth readings of the outgoing states, including band-integrated linear spectra or smooth distance integrals carried as extra states. Use ordinary smooth equations off the crossing and smooth observations, with bounded derivatives locally. Do not include derivative probes or point evaluations of the field inside a changed cell.

On the crossing charts we can extend the response locally to continuous potential values using exactly those charts with the common entry and exit conversions. Only the restriction to smooth admissible wells is interpreted physically. The response is continuously differentiable in the sup norm. Indeed the first variation solves the linearized field-clock equation with forcing $f_V u$ for a perturbation $u$ of the potential. The locally uniform Taylor remainder of $f$ and Gronwall give differentiability, and the same variational equation gives continuity of the derivative. Smooth event maps and a finite composition preserve this conclusion. In particular on a small neighborhood

$$
 \|DF_W[u]\|\le C_*\int_I |u|\,dx. \tag{2}
$$

The derivative is taken with common exterior data. Uniform bounds suffice to pass to the finite spectral integrals.

Define $R(W)$ to be the dimension of the span in $\mathbb R^d$ of $DF_W[b]$ for smooth bumps supported compactly in the interior of $I$ away from zero. Each such direction is admissible for sufficiently small coefficients because the slope has a margin on its support. The rank is lower semicontinuous by persistence of a nonzero finite minor. **Points of locally constant rank form a relatively open dense set.** In every nonempty relatively open set choose a point of maximal rank there. A witnessing minor keeps this rank in a smaller neighborhood (the zero case is immediate). Moreover (2) shows that a smooth central edit also maps into the same span, by cutting out a shrinking neighborhood of zero and using that a finite-dimensional subspace is closed.

At a locally constant point $V$ take $R=R(V)$ such bumps $b_i$ with independent images. Pick $R$ rows by a projection $P$ giving an invertible minor. With $\Delta=V_r-V$ from Section 4, consider

$$
 W(t)=V+t\Delta+\sum_{i=1}^R u_i(t)b_i,\quad
 P F(W(t))=P F(V),\qquad 0\le t\le1.
$$

For small radius the central edit misses all the compensator supports. The implicit function theorem with sup-norm parameter $t\Delta$ gives a single smooth-in-$t$ small branch starting from $u(0)=0$ for the whole segment. Equivalently the Jacobian on the chosen rows stays uniformly invertible near the reference. Differentiating and using (2) yields $|u'(t)|\le C'\|\Delta\|_1$. Convex interpolation of the two wells preserves strict slope away from zero and a positive leading coefficient of finite even order at zero. The bumps preserve slopes on their support by smallness. Thus the path stays admissible and in the constant rank neighborhood.

The derivative of the **whole** output vector is in the span of the $R$ bump images at $W(t)$ by (2) and constant rank. Its selected rows vanish. The minor is invertible, so the derivative itself vanishes. This also covers rank zero with no bumps. Consequently $F(W(1))=F(V)$ exactly, the central order is $2p$, and the compensating coefficients are $O(r^{2m+1})$. The same constant-rank argument on a permitted early rolling interval works for the spiked shapes: their slopes retain at least half the original lower margin there and compensators are $O(r)$. Local constancy is relative to the corresponding editable family. No rank claim at a specified observed cosmology is required or made.

## 6. Reconstruction and tests

For data $y$ and a stated acceptance region, range over background histories and nuisance parameters satisfying Section 2 and all other background equations, impose common single-valued smooth realization and matching at turns, propagate the scalar and other perturbations with the stated initial conditions, and retain just those whose readings lie in the region. Project this feasible set onto the feature of interest. Necessity follows from the equations and sufficiency from the realization and propagation argument. For instance a windowed kinetic upper limit can use the explicit norm bound in Section 2. An interval for a ratio of averaged dilution rates requires the energy above the floor in the denominator to be bounded away from zero.

There is a sharper conclusion than a general recipe for the minimum order. For the transverse freely shaped family, **the closures of the prediction sets for every finite even order coincide** by the two-way construction in Section 4. Any continuous misfit therefore has the same infimum for all these orders. For a positive definite fixed covariance $C$, this applies directly to $\|C^{-1/2}(F-y)\|^2$. A model strictly inside an error region can be replaced by any order while remaining inside. At a singular boundary point no exact equivalence is asserted. Parameter penalties, restricted splines, bounded higher derivatives, a prescribed onset profile or external probes can break this equivalence. Neither posterior weights nor actual evidence for an early episode follow without data and priors.

The prior [analytic reconstruction](https://github.com/OpenRSI-Foundation/physics-commons/issues/3212) addressed ideal backgrounds and averaged wells. Relevant comparisons include [Moss et al.](https://arxiv.org/abs/2109.14848), [the EDE review](https://arxiv.org/abs/2302.09032), [geometric reconstruction](https://arxiv.org/abs/2604.25813), [an additional photon interaction](https://arxiv.org/abs/2605.24341), and [Wang, Ye and Piao on the post-peak signal](https://arxiv.org/abs/2611.27069). Sensitivity to the resolved post-peak shape in a restricted model is compatible with all the ambiguity results here. This analysis does not run a Planck or BAO likelihood. It supplies constraints and degeneracies for a shape-free reconstruction with the stated transfer and coverage assumptions.

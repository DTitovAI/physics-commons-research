# Tests for proposed spectral laws and what directional data can identify

Notation is that of [the flux theorem](flux.md). All predictions here concern the total energy, except where the kinetic part is identified explicitly. No assumptions of self-similarity or isotropy enter the identities.

## 1. A constraint on tails in a growing range

Let $M_h,M_z$ be the directional marginals of $E=E_K+E_P$, ignoring the undamped origin, $k_b=N/U$ and $\gamma=\epsilon_K/I$. For $d=h,z$ put
$$
 \chi_d(A)=\frac{2\nu}{I}\int_A d^2\,dE,\qquad
 \chi_d=\chi_d(\text{all}),\qquad \chi_h+\chi_z=1 .
$$
Then
$$
 \frac{\Pi_h(H)}I={\bf1}_{H\ge k_f}-\chi_z(h\le H)-e_h,\qquad
 0\le e_h\le\gamma(1+A)(H/k_*)^2,                                \tag{12}
$$
where $A$ is the potential-to-kinetic ratio of (4). The corresponding vertical formula is $1-\chi_h(z\le Z)-e_z$, with the same error bound at $Z$. This follows by splitting the dissipation measure into the two derivatives. In particular a horizontal gain $j=-\Pi_h(H)/I>0$ below the force needs $\chi_z\ge j-\gamma(1+A)(H/k_*)^2$.

Consider a proposed vertical power law, in octave form so that it covers discrete spectra. For integers $0\le i<m$, suppose
$$
 M_z([2^i k_b,2^{i+1} k_b))\le C U^2\,2^{(1-p)i},\quad
 t_z=\chi_z(z\ge 2^m k_b).
$$
No tail beyond those octaves is discarded. By bounding the weight by the upper endpoint of each octave,
$$
 \chi_z\le t_z+\frac{\gamma}{R}
        \left(1+A+8 C\sum_{i=0}^{m-1} 2^{(3-p)i}\right).          \tag{13}
$$
The law starting at $k_b$ with constants of this size is an explicit hypothesis. A measured finite inertial range alone does not control $t_z$.

Consequences for $A,C=O(1)$, fixed exponent $p$ and $t_z=o(1)$:

* For $p>3$ one has $\chi_z=o(1)$ for any $m$. The same holds for $p=3$ with $m=o(R)$. Thus throughout $H=o(k_*)$, $\Pi_h(H)/I={\bf1}_{H\ge k_f}+o(1)$. A nonvanishing horizontal net gain of **total** energy below forcing is incompatible with these assumptions.
* If the gain has a positive lower bound, $p=3$ requires $m\gtrsim R$. A cutoff at a fixed power of $R$ times $k_b$ cannot suffice. For $p<3$ one needs $2^m\gtrsim R^{1/(3-p)}$. For instance $p=5/3$ needs a range reaching at least order $k_b R^{3/4}$. This last exponent is necessary for that ansatz and does not select it.
* Swapping directions gives the corresponding restriction. Both direction-wise second moments cannot be negligible, even in the absence of any claim about the horizontal gain. The joint tail could instead contain a dissipation fraction missed by extrapolating the fitted powers.

A kinetic-only test requires no assumption on $A$. Apply the octave argument to $E_K$ with $A=0$ and subtract at most $\epsilon_P/I$ from any claimed gain before bounding its kinetic dissipation part. Here this subtraction refers to the parts of **total dissipation** in (2). The nonlinear kinetic flux by itself contains a buoyancy conversion term.

## 2. Sharp bounds from one-dimensional spectra at the level of energy budgets

A separate inverse problem arises when only the two one-dimensional spectra are archived. There are sharp envelopes even without a power law. Work first with a finite nonnegative array of total energy, or a finite measure with finite second moments. Regard both marginals as having mass $m_0$. Keep the origin if its mass is unconstrained. If specified atoms or positive lower bounds at atoms are to be kept, subtract that fixed array, carry out the argument for the remainder, then add its fixed dissipation back. Take $H$ and $b=M_h([0,H])$. Write $Q_z(u)$ for the nondecreasing generalized inverse of the cumulative vertical mass on $0<u<m_0$. Then
$$
 \int_0^b Q_z(u)^2\,du\ \le\
 \frac{D(h\le H)}{2\nu}-\int_{h\le H} h^2\,dM_h
 \ \le\ \int_{m_0-b}^{m_0} Q_z(u)^2\,du.                         \tag{14}
$$
Indeed horizontal rows below the cutoff select exactly mass $b$ of the vertical marginal. Filling from the smallest or largest $z$ gives the extrema, splitting atoms if needed. More explicitly, pair $Q_h(u)$ with $Q_z(u)$ or $Q_z(m_0-u)$ using Lebesgue mass $du$. The first pairing gives all lower bounds simultaneously and the second gives all upper bounds simultaneously, **also for the exchanged vertical inequalities**. The input required by the total budget is unchanged by these rearrangements. If kinetic and potential marginals are separately known apply the bound to each and sum. For example the forcing atom must contain kinetic mass at least $(I/F)^2$ by Cauchy–Schwarz against the cosine of norm $1/\sqrt2$. This lower bound can be reserved first.

These extrema concern nonnegative arrays with the stated marginals and reserved masses, with no extra forbidden cells, dynamical conditions or fixed conversion. Further information such as a prescribed zero at the origin may require constraints on the remaining array. Such extrema need not be attained by solutions of the differential equations.

## 3. Even both flux curves can miss the radial distribution

There is an exact example at the level of (1)–(2). Use a cubic lattice, $h,z\in\{1,2,3\}$, take $v=(5,-8,3)$, and put
$$
 E^{\pm}_{ij}=|v_i v_j|\pm v_i v_j.
$$
The two arrays are nonnegative. Since $\sum_i v_i=\sum_i i^2v_i=0$, both marginal spectra, both directional flux curves and the total dissipation coincide. But for $\sqrt2\le K<\sqrt5$, the ball contains only the first cell of this block. Its two dissipation masses differ by $2\nu\cdot 2\cdot 50=200\nu$. One can add identical forced atoms at $(k_f,0)$, e.g. $k_f=3$, and choose the common input to equal the total dissipation. The two arrays then agree on all the stated directional data and differ on inverse radial flux. This is a minimal square example on distinct radii per axis. With at most two distinct vertical radii each row's mass and second moment already fix it, and likewise interchanging axes. This ambiguity is about inference from these data, not two realizations of a stationary turbulent state.

### Comparison

[Alexakis and Biferale](https://arxiv.org/abs/1808.06186) review fluxes and cascades. [Lohani and Shukla, Fig. 6](https://arxiv.org/abs/2607.01981) report **kinetic** directional fluxes and discuss redistribution. [Alam, Verma and Joshi, Physics of Fluids, DOI 10.1063/5.0283094](https://api.crossref.org/works/10.1063/5.0283094) study directional transport with vortical forcing (abstract and metadata only). Equation (2) is a standard stationary budget. The proposed additions are the quantitative wave and axial exceptions (5)–(11), necessary ranges for power-law extrapolations, and identifiability tests. No claim of an unconditional spectrum or historical priority follows from this comparison.

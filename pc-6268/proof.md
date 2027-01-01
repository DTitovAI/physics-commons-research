# The cyclic representation on the prime lift of a Reeb iterate

Denis Titov · [PC-6268](https://openrsi.foundation/openrsi-physics/commons/p/PC-006268/)

## 1. Result

Let $x$ be simple and $x^k$ isolated as in the question. Use the prescribed iterated trivialization and Hamiltonian lift. All groups are local and have rational coefficients. Write $G=\mathbb Z/k$, $V=HF_*(\varphi^k)$, with the cyclic action by time translation **including its orientation-line map**. In the convention $W[-1]_j=W_{j-1}$, we prove
$$
 CH_*(x^k)\simeq V^G,\qquad
 SH_*(x^k)\simeq V^G\oplus V^G[-1].
$$
The isomorphisms here are of graded vector spaces. The underlying representation calculation is on ordinary local symplectic homology upstairs. We do not require a canonical splitting or a simultaneous choice of regular equivariant Floer data.

Use [Çineli, Ginzburg and Gürel (CGG), §2.4](https://arxiv.org/pdf/2410.13093#page=17). Write $y$ for the simple orbit on the $k$-fold cyclic cover of the isolating tube. The lifted orbit closes for the first time after $k$ base turns by simplicity and cyclic monodromy. Any nearby closed orbit of the same winding would project to a nearby iterate, so isolation lifts. Regular local perturbations give finite complexes in the compact isolating region. By Lemma 2.9, $SH_*(x^k)=SH_*(y)^G$. By (2.10) downstairs, $SH_*(x^k)$ has Hilbert polynomial $(1+t)$ times that of $CH_*(x^k)$. By the prime comparison [Fender, Theorem 1.1](https://arxiv.org/pdf/2010.01438), equivalently CGG (2.16) upstairs, the graded dimension of $SH_*(y)$ equals that of $V\oplus V[-1]$ before taking invariants.

It thus suffices to compute the deck representation on $SH_*(y)$. We will obtain a two-step filtration. The prime dimension formula eliminates the only possible connecting map. The device to obtain this filtration is to compensate the deck transformation by time translation **before** perturbing the phase circle. This permits a perturbation with just two phase values for every $k$.

## 2. A deck-periodic suspension

Normalize the lifted period to one by a positive constant rescaling of the form. Use tube coordinates $(\theta,z)\in\mathbb R/\mathbb Z\times B$ upstairs, with angle equal to time on the core, and take the deck generator $D(\theta,z)=(\theta-\delta,z)$ where $\delta=1/k$. These coordinates can be taken by lifting from downstairs, with the specified transverse frame and the transverse slice tangent to the contact plane along the core. Take standard symplectic coordinates $\sigma$ for the restriction of $d\alpha$ to each slice. The parametric Darboux construction about $0$ uses periodic data downstairs, with differential the prescribed frame there. In particular, the derivative along the core of the transverse dynamics uses exactly the iterated lift. On the tube
$$
 d\alpha=\sigma-d_z H(\theta,z)\wedge d\theta,\qquad
 H(\theta+\delta,z)=H(\theta,z),\qquad H(\theta,0)=d_z H(\theta,0)=0.
$$
Indeed closedness makes the remaining mixed one-form closed on each ball, and we normalize its primitive at zero. Use $\iota_{X_H}\sigma=-d_z H$. The characteristic direction is $\partial_\theta+X_{H_\theta}$. Write $F_{b,a}$ for the transverse flow from angle $a$ to angle $b$. Thus $F_{1,0}$ is the return germ $\varphi^k$, and the time shift by $\delta$ on the Hamiltonian $H$ induces precisely the iterated cyclic action. Changing the sign chosen for the deck generator merely inverts the correspondence of generators.

For completeness we describe the symplectic deformation in the spirit of [Fender, §3](https://arxiv.org/pdf/2010.01438#page=16). In a small interval about $r=1$ use
$$
 \omega_s=(1-s)(dr\wedge d\theta+d\alpha)+s\,d(r\alpha),
 \qquad 0\le s\le1.
$$
All are deck invariant and exact. At the core the radial pairing with the characteristic is one, and the transverse restriction is standard. On each $r$-level the restriction is $(1-s+sr)d\alpha$. Thus the forms are symplectic near the core uniformly, and the characteristics of a radial Hamiltonian have the same unparametrized return maps. Take $f(r)=r+c(r-1)^2/2$ with $c>0$ small. A nearby one-periodic orbit has angular degree one, so its transverse start is fixed by the once-around return at its initial angle. These fixed points are uniformly isolated at zero, by conjugacy via $F_{\theta,0}$ over a compact interval of angles. On the core cylinders the angular speed is $f'(r)$ and hence a one-periodic orbit has $r=1$. This proves uniform isolation throughout the deformation. Local continuation is deck equivariant. Alternatively apply relative Moser on a smaller tube. The derivative of the form has primitive $(r-1)(\alpha-d\theta)$ vanishing on $r=1$, with deck-invariant Moser field. This reduces to continuation for Hamiltonians with fixed symplectic form and preserves the grading.

We may accordingly work at $s=0$, with
$$
 \omega_0=dr\wedge d\theta+\sigma-d_z H\wedge d\theta.
$$

## 3. Compensate the rotation

For an autonomous Hamiltonian in the tube, arbitrary time translation acts trivially on its **ordinary total local Floer homology**. This statement concerns the whole isolated family, including all its phases. To recall the argument, compute with a sufficiently small regular perturbation and push the data and orientation lines by time shift $b$. Identify the shifted complex's homology back by small continuation. As $b$ varies from zero to the desired shift, the map in a reference complex is constant by continuation naturality. More explicitly, over a short interval the shifted regular generators and rigid trajectories are just the translates of the original ones. The close-data continuation induces this identification, with determinant lines transported along the interval (at the constant homotopy the degree-zero continuation solutions are the trivial cylinders, and compactness and regularity give the close-data identification). Subdivide and use path independence of small local continuation. At zero the map is identity. This does not assert that shifting an iterate of a time-dependent transverse Hamiltonian acts trivially.

Consequently the action of $D$ on the original group equals the one induced by
$$
 (\mathcal A u)(t)=D u(t+\delta).
$$
If $q=\theta-t$ is phase, $\mathcal A$ just shifts its time argument. Take $g(q)=\cos(2\pi q)$ and use the Hamiltonian
$$
 f(r)+\epsilon g(\theta-t),\qquad \epsilon>0
$$
in a smaller tube, with any necessary cutoff outside it. The homotopy from zero to this perturbation preserves $\mathcal A$, which has order $k$. The induced action on homology commutes with continuation along this homotopy. Here and below this follows by applying the symmetry to Floer cylinders, mapping to the transformed auxiliary data, and then using continuation independence. The orientation maps are the ones on determinant lines, as in the cyclic construction of [Çineli and Ginzburg](https://arxiv.org/pdf/1902.06369#page=12). The tube frame used for the deck lift is pulled back from downstairs. Its deck action has identity matrix in that frame.

### Orientations and continuation

Here are details of the lift of the symmetry. We use ordinary exact local Floer theory in a precompact tube, with the usual regular perturbations, coherent determinant gluing, continuation and continuation homotopy. For the local isolation argument see also [Ginzburg–Gürel, §3](https://arxiv.org/abs/0709.4077). For the signed rotation we use [Çineli–Ginzburg, §3, especially Proposition 3.2](https://arxiv.org/pdf/1902.06369#page=13).

In the pulled-back frame along an orbit $u$ choose a Fredholm orientation operator $C_u$ on a plane with a cylindrical end having its asymptotic operator. Its line is $\det\ker C_u\otimes(\det\operatorname{coker}C_u)^*$. On the translated datum use the rotated cap. With end coordinate $z=\exp(2\pi(s-it))$ the rotation $z\mapsto e^{-2\pi ib}z$ induces $t\mapsto t+b$. Pull back the kernel and cokernel (including the target forms) by this rotation. This defines $\tau_b^{\mathfrak o}$, with the usual identification of cap choices by deformation fixed on the end. For the deck map also apply the bundle differential. The maps compose as the changes of variables do. A full turn is the identity on sections, target forms and hence determinant lines. This does **not** force a rotation through a proper fraction of a turn to act positively on a fixed line. Comparing with the chosen orientation of the target cap gives exactly the sign in the cited construction.

Conjugation of the Floer operator induces the corresponding cylinder map. On a glued cap and cylinder the conjugations agree on the common end, so they give a map of the kernel-cokernel gluing exact sequences, first on the pregluing data and then on their continuation to the glued operators. The cutoff in the neck depends only on its axial coordinate. Thus the determinant isomorphisms commute. The translation direction $\partial_s u$ goes to the same positive translation direction for the transformed solution. This proves the chain-map identity including signs for differentials, and for continuation cylinders the same argument has no translation factor to remove. The index-zero trivial cylinder gives the identity under gluing. These constructions use maps *between* complexes with transformed data. They require no regularity assertion for invariant perturbations.

To make the short-shift argument above precise, start at regular data. For the small return continuation from $\tau_b u$ to $u$ choose a path tending smoothly to the constant homotopy at $b=0$. For a fixed nondegenerate orbit the constant cylinder has invertible linearization $\partial_s+A_u$, since $A_u$ is self-adjoint and invertible. Splitting into its spectral modes gives an inverse by forward or backward exponential integration with decay bounded by the spectral gap. The cylinder therefore has a unique nearby continuation $v_b$. The glued operators $C_{\tau_bu}\#D_{v_b}$, with the cap transported by rotation, vary continuously from the glued operator for $b=0$. Their orientation sign stays positive. No other rigid continuation solutions persist for sufficiently small $b$: a limiting broken configuration for constant regular data and index zero cannot contain a nonconstant trajectory, since each such trajectory has index at least one before translation. Local compactness is justified below. Thus the continuation cancels the short translation with its line transport. Subdivision and the composition rule give the assertion for arbitrary $b$ on total homology.

For the unperturbed reference choose a time-independent deck-invariant compatible structure, obtained by averaging a metric and applying polar decomposition with the symplectic form. Use a smooth cutoff $\chi(r,z)$ equal to one near the core, supported inside the tube, for the term $\epsilon g(\theta-t)$. Thus $H_\epsilon(t+\delta,D^{-1}p)=H_\epsilon(t,p)$, also on the cutoff annulus. Shrink the tube first. Compactness of solutions of the Hamiltonian ODE and isolation at $\epsilon=0$ exclude new winding-one orbits in the closed annulus for sufficiently small perturbations. The relative Moser field in §2 has zero first jet along the core because its defining primitive has two vanishing factors there. In the slice Darboux step the transverse form has already been normalized at zero by the chosen frame, so the radial homotopy primitive of the difference is $O(|z|^2)$ and the chart differential there is the identity in that frame. Both constructions are uniform by periodicity. Transporting homotopies by the symmetry and identifying the end data by continuation gives commuting maps on homology, using the same gluing argument.

## 4. Two local products

The equations in the first two variables and the transverse equation are
$$
 \dot q=c(r-1),\qquad \dot r=-\epsilon g'(q),\qquad
 \dot z=(1+\dot q)X_{H_{t+q}}(z).
$$
Nearby one-periodic solutions have degree zero in $q$ and thus a real periodic lift. With $\bar q$ its mean,
$$
 \int|\dot q|^2=c\epsilon\int(q-\bar q)(g'(q)-g'(\bar q))
 \le\frac{c\epsilon\|g''\|_\infty}{4\pi^2}\int|\dot q|^2.
$$
Choose $\epsilon$ small. Only the constant phases $q_i=0,1/2$ survive for positive perturbation, with $r=1,z=0$ by transverse isolation. At zero all constant phases occur. This also verifies isolation for the entire homotopy. The two action values are separated by $2\epsilon$.

Near a constant phase choose a real branch of $q$. The following **local** time-dependent change works even for a degenerate transverse return:
$$
 \Phi_t(r,q,w)=(r,t+q,F_{t+q,t}w).
$$
It is $\delta$-periodic up to the angle translation, with $D\Phi_{t+\delta}=\Phi_t$, and exactly one-periodic. At fixed $t$ it pulls $\omega_0$ back to $dr\wedge dq+\sigma$. In fact $\partial_q$ maps to the characteristic and the maps on transverse balls are symplectic. The time derivative of the transverse entry is
$$
 X_{H_{t+q}}(F_{t+q,t}w)-dF_{t+q,t}(w) X_{H_t}(w).
$$
It follows either by substitution or by subtracting the generator of this coordinate change that the transformed Hamiltonian up to a time function is
$$
 \tfrac c2(r-1)^2+\epsilon g(q)+H_t(w).
$$
The transformed symmetry is pure time shift by $\delta$. We make no global choice of the branch around the phase circle.

Here are the grading and sign checks. At either orbit the differential on the transverse factor is $d_0 F_{t+q_i,t}$, a loop contractible as a $\delta$-periodic loop by replacing the upper endpoint by $t+s q_i$, $s\in[0,1]$. The other block is the identity in the radial and angle frames. Thus the coordinate change gives no Maslov shift, and its map on orientation lines intertwines translation. Equivalently the contraction extends the frame change over the auxiliary determinant caps respecting the rotation by $\delta$. The fact the original orbit winds in the tube causes no extra sign because we use the pulled-back trivialization throughout and define the end orientation operators in that frame. For the base Hamiltonian the critical points are nondegenerate for small positive $c,\epsilon$. Its two local lines lie in degrees 0 (saddle) and 1 (minimum) in the convex radial homology convention of CGG, by the small Hamiltonian index in a two-plane. Translation acts as $+1$ on each since the orbit and linearized data are constant in time and the translation extends to a connected circle of rotations of the orientation operator. On the transverse factor it is the actual Floer shift, including the possible minus sign for a bad iterate.

Local product Floer homology now gives $V$ and $V[-1]$ as $G$-modules. For clarity one can use regular local transverse perturbations with split almost complex structures and keep the nondegenerate base factor fixed. Cylinders split, the base component within a single window at this critical point is constant by energy, and the determinant line is the ordered tensor product of the two orientation lines. Time translation preserves their order, and return continuation can be taken split. This proves equivariance even when the regular transverse data are not themselves shift invariant. The time-dependent charts need only be defined along the local orbit tubes for this computation, since local trajectories and continuation solutions for sufficiently small auxiliary perturbations stay in those tubes.


### Details of the local identifications

For $q$ in compact chart intervals, shrink to a time-independent ball $B'$ about zero on which $F_{t+q,t}(B')$ stays in $B$, also for fractional $q$ along the contraction. This follows from uniform continuous dependence on bounded time intervals. For a primitive $\lambda_\sigma$ of $\sigma$ vanishing at zero, put $\lambda_0=r\,d\theta+\lambda_\sigma-H\,d\theta$. Use action $\int\lambda_0(\dot u)-H_{\rm tot}\,dt$. The identity
$$
 \partial_t\Phi_t+d\Phi_t X_{\rm split}=X_{\rm tot}\circ\Phi_t
$$
holds by the formula in §4. Pulling back $J$ by $d\Phi_t$ therefore conjugates the Floer equation, including an $s$-dependent continuation supported in the chart since $\Phi_t$ is independent of $s$. The first variations of the two action functionals coincide. With primitive $(r-1)dq+\lambda_\sigma$ downstairs in the chart they have the same value $-\epsilon g(q_i)$ on the central orbit, hence agree on the connected chart loop space. A local Hamiltonian perturbation is pulled back as a function on both sides. Reversing the action convention interchanges the windows without changing this argument.

Choose $0<c\epsilon<1$. The base linear Hamiltonian system is hyperbolic at the saddle and has frequency $2\pi\sqrt{c\epsilon}\in(0,2\pi)$ at the minimum. Thus its asymptotic operator has no zero eigenvalue, and the base cylinder operator is invertible by the spectral argument above. With the base datum unchanged, base energy in the product counts from that point to itself is zero. Regular transverse differential and continuation data thus give regular product counts, also in the parameterized homotopies. For orientation lines take the base factor first. The shift has degree zero and never permutes factors. The conventional tensor differential sign for a fixed base degree is the same before and after transport, giving the usual shifted complex. A split constant-in-time base cap can be rotated through a connected circle, so its action is positive.

For nearby loops, contract the chart domain to the center by radial scaling in $(r-1,q-q_i,w)$ and evaluate the frame differential along that contraction, in the product frame and the target frame with angular vector $\partial_\theta+X_H$. This gives a homotopy of symplectic matrices intertwining the shift of the data. At the center complete it by the periodic contraction in §4. It follows that the frame comparison extends over the auxiliary caps equivariantly for the whole orbit of any perturbed loop. For compatible structures the same transport is available by interpolating their metrics and polarizing. Orientations transport by determinant gluing, so no additional sign arises away from the center.

## 5. Action filtration and descent

We detail the isolation and filtration arguments, replacing a loop-distance inference that does not control pointwise escape.

**Compactness on a buffer.** Choose nested closed tubes with the core strictly inside the smaller one and the larger one contained in the coordinate neighborhood. Use the larger one for estimates. Consider cylinders contained in the larger tube for smooth data with uniform derivative bounds, uniformly compatible metrics, and Hamiltonians tending locally smoothly, also after translation in $s$, to a fixed $s$-independent Hamiltonian. If the energies tend to zero then any sequence translated in $s$ has a subsequence converging smoothly on compact subcylinders to a periodic orbit. Indeed on each bounded subcylinder the equation bounds $\partial_tu$ by a uniform constant plus a constant times $|\partial_su|$. If derivatives blow up on an interior compact set, take a point maximizing the derivative times distance to the edge of a slightly larger subcylinder and rescale by the reciprocal derivative there. The derivatives are bounded by twice the normalized value on each fixed rescaled disk eventually, the Hamiltonian term tends to zero, and interior elliptic estimates give a limit with derivative of norm one at the center. The rescaled $s$-energy on each disk tends to zero by conformal scaling, so the limit is independent of $s$ and, by its Cauchy–Riemann equation, constant. This is impossible. Elliptic bootstrapping and a diagonal subsequence now give the assertion. The image condition imposes no boundary condition on the equation, which is defined on an ambient neighborhood.

In particular, a trajectory touching a fixed closed space-time shell disjoint from all limiting orbit graphs costs a uniform positive energy. Otherwise translate its hitting point to $s=0$ and use compactness of the time circle and the preceding conclusion. This tests actual points of cylinders, including at the boundary of the smaller tube. For the **total** local theory apply this first at $\epsilon=0$, where all core phases have the same action. As $\epsilon\to0$ the end action spread and the action error in a short continuation go to zero. Thus local moduli spaces for sufficiently small perturbations cannot touch the outer shell. This argument includes the homotopy from zero, its translates and homotopies between such choices. It suffices to count local trajectories contained in the larger tube. There is no need to exclude unrelated global trajectories that leave it. Exactness excludes spherical bubbling in the local compactifications.

**Order of choices.** Fix $k$, the tubes, $c$ and the cutoff, then fix a sufficiently small positive $\epsilon$ as above. Choose disjoint inner space-time neighborhoods of the two orbits with closed buffers in the two charts. One may choose the reference compatible structure equal to the chart pushforward of a product near each orbit by interpolating metrics with invariant cutoffs. Take a fixed time-independent standard structure on the transverse ball and the standard base structure here. This choice is invariant under the combined symmetry. The neighborhoods can be chosen independent of small $\epsilon$ since their centers and chart formula do not move. Apply the shell argument now at fixed $\epsilon$ to obtain $\kappa>0$ against leaving a window neighborhood for both local counts and auxiliary continuation. The limiting Hamiltonian in this second application is $H_\epsilon$. The only graphs are the two computed in §4.

Use arbitrary global regular auxiliary data near this reference for the total complex. No simultaneous regular extension of a prescribed split differential is required. A sufficiently small Hamiltonian perturbation has all local orbits in the inner neighborhoods, by compactness of the ODE. Use ordinary local continuation **inside** each chart to compare its restricted data with independently chosen regular split data there. For these maps and the homotopies comparing translated maps the same within-window energy bound applies. Hence the differential on a subquotient is exactly the local one there. This avoids an assumption of genericity for a fixed split datum in the cross-window moduli spaces.

**Action budget and group relation.** For the descending-action convention the bound on a continuation is
$$
 E(u)\le {\cal A}_{-}(u_-)-{\cal A}_{+}(u_+)+
 \int_{\mathbb R}\sup_{t,p}|\partial_s H_{s,t}(p)|\,ds.
$$
The last term dominates either signed action error, including $\int\sup_{t,p}\partial_s H_{s,t}(p)\,ds$. The same bound holds for each member of a parameterized homotopy. Take every endpoint action within $\eta$ of its window center and every elementary interpolation with integrated error below $\eta$, where $20(k+1)\eta<\min(\kappa,\epsilon)$. These choices are possible by smooth approximation, monotone time cutoffs of linear interpolations and arbitrarily small regular perturbations. Concatenation adds errors. Smooth neck stretching with constant ends and convex interpolation of the Hamiltonian paths keep even the homotopy errors below $4(k+1)\eta$, allowing regularization. Compatible structures may vary in a fixed bounded family with precompact translated data. Within a window energy is below $\kappa$ and no operation can go from the lower to the upper window across the gap $2\epsilon$. The midpoint defines the lower subcomplex and the upper quotient.

Write $R_i$ for pushforward by $\mathcal A$ from the $i$-th shifted datum to the next, and $C_{i+1}$ for return continuation to the preceding datum, obtained by translating one interpolation. Then $R_i C_{i+1}= C_{i+2}R_{i+1}$ by conjugation of the signed counts. Consequently $(C_1R_0)^k$ is $C_1\cdots C_k$ composed with the full rotation and deck power, both identity on the lines. By continuation gluing, followed by contraction of the concatenated path to the constant path with fixed ends, the product of the continuations is chain homotopic to the identity. These homotopies respect the filtration by the preceding budget. Thus on total, subcomplex and quotient homology we have genuine $G$-actions and an equivariant exact sequence. By the local comparison with product data the actions on its windows are the signed shifts calculated above. On total homology, transport back through the small $\epsilon$ homotopy identifies the action with the compensated symmetry at zero, hence with the deck map by §3.

The sum of dimensions of the two window groups equals $\dim SH_*(y)$ by the prime comparison in Section 1 and continuation for the total isolated family. A nonzero connecting homomorphism would decrease the total dimension by twice its rank. All connecting maps vanish. The resulting graded short exact sequences of rational $G$-modules split by averaging, so
$$
 SH_*(y)\simeq V\oplus V[-1]\quad\text{as graded }G\text{-modules}.
$$
There is also a grading check independent of the two-plane sign convention. If the two product shifts are $a,b$ and $V\ne0$, the split graded dimensions and the prime comparison imply $(t^a+t^b)P_V=(1+t)P_V$, forcing the unordered shifts to be 0 and 1. If $V=0$ all groups in question vanish.

Descent gives the asserted formula for $SH_*(x^k)$. In the Laurent polynomial ring of graded dimensions the rational local Gysin formula (CGG (2.10), using vanishing of the local shift operator over the rationals) gives
$$
 (1+t)P_{CH(x^k)}=(1+t)P_{V^G}.
$$
Cancel $1+t$. Local groups have finite graded support, so equality of these polynomials gives exactly the required graded isomorphism for $CH$. 

The proof handles arbitrary isolated iterates. In the nondegenerate bad case the invariant part vanishes, as required. No assertion about integral descent, canonical splitting, or non-isolated iterates is made.


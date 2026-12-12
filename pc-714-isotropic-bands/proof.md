# A common homogeneous isotropic initial law with different future spectra and transfers

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Research manuscript for [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Developed with OpenAI Codex. Proposed mathematical result for review.

## 1. Claim and information class

Consider unforced incompressible Navier–Stokes on three-dimensional Euclidean space with viscosity $\nu>0$. We use random fields of finite mean kinetic energy per unit volume. We require paths to have uniformly local finite energy, strong local $L^2$ initial trace, local energy equality and smoothness at positive time. Spatial homogeneity, isotropy including reflections and mixing refer to the law of the entire path under **spatial** motions. Mixing means $\mathbb P(A\cap \tau_x B)\to\mathbb P(A)\mathbb P(B)$ as $|x|\to\infty$ for any two fixed events. No stationarity in time is required.

**Theorem (conditional on the HWY whole-space inputs).** Assume the profile and linear estimates of [the localization lemma, §1](localization.md) from [Hou, Wang and Yang (HWY)](https://arxiv.org/abs/2509.25116v3). For each prescribed positive viscosity and arbitrarily large prescribed lower bound on a length-based initial Reynolds number, there is a homogeneous, isotropic, finite-range dependent initial law with the following properties.

* Two deterministic, spatially equivariant maps of this **same initial field** give two different admissible path laws. Both are spatially mixing. They use the same force (zero), viscosity and **full** initial probability law. A common initial sample can be used for both paths, giving equality of the initial velocities almost surely.
* There is a positive time $t_*$ and a nonzero smooth radial filter supported in an annulus away from zero where the two expected filtered kinetic energies are different. So are the cumulative nonlinear transfers into this band. The future longitudinal two-point correlations differ at some separation. The energy spectra have densities. Each of the two scalar observables ranges over a nondegenerate interval as the deterministic map varies.
* More quantitatively, for fixed viscosity and prescribed Reynolds lower bound, one can choose the same filter, time and $c>0$ for a family of such examples indexed by a tolerance $\eta>0$. For one map the band energy and the absolute cumulative nonlinear input are each below $\eta$, while for the other both are above $c$. The common input law within a pair may depend on $\eta$.
* Smooth-start variants yield a failure of uniform continuity and a finite-moment obstruction. Section 7 develops the interpolation step. The [smooth mixing extension](smooth.md) gives, for each prescribed finite order, smooth spatially mixing laws with all initial moments through that order identical, initial finite-range dependence and a fixed positive prediction gap independent of the chosen order. The laws and their initial amplitude bounds may change with the order.

The length used in the Reynolds number is the core length $R$ in the construction, comparable up to fixed constants to the radii of the marker fields and the site spacing. We make no assertion of inertial-range scaling or a viscosity-independent separation over a prescribed time interval. There are singularities in the common initial field of the main theorem. The result does not imply nonuniqueness from a common smooth initial velocity.

Thus a unique prediction of these statistics from the initial law and viscosity alone is impossible **over this solution class**, if the stated analytic inputs hold. Neither a universal physical selection principle nor the evolution of a given selected turbulence model is specified by this conclusion.

## 2. Observables and balance

Use viscosity one in the construction. Write $P$ for solenoidal projection. For a real smooth radial Fourier multiplier $\phi$ compactly supported away from zero let $J$ be its convolution operator. Use angular frequencies (period $D$ corresponds to $2\pi k/D$). Put
$$
 E_\phi(t)=\tfrac12\mathbb E|Ju(t,0)|^2,\qquad
 D_\phi(t)=\mathbb E|\nabla Ju(t,0)|^2,\qquad
 I_\phi(t)=-\int_0^t\mathbb E[Ju(s,0)\cdot JP\operatorname{div}(u^{\otimes2})(s,0)]\,ds .
$$
This convention measures nonlinear input into the weight $\phi^2$. It distinguishes that input from direct viscous loss. The multiplier of $JP\operatorname{div}$ is smooth and compactly supported, so all these convolutions have rapidly decaying kernels. For fields with a deterministic bound on $\sup_{0<t\le T}\|u(t)\|_{2,R}$ (notation of the localization lemma), they and fixed spatial derivatives are bounded, including the term acting on $u^{\otimes2}$ by its local $L^1$ bound. The filtered equation and strong local trace therefore imply
$$
 I_\phi(t)=E_\phi(t)-E_\phi(0)+\nu\int_0^t D_\phi(s)\,ds.
 \tag{1}
$$
In taking the expectation of the Laplacian term use spatial homogeneity to set the expected divergence of the smooth bounded product to zero. One can equivalently integrate over periodic cells for periodic solutions with random phase. At zero, local convergence extends to the tested quantities by the deterministic tail bounds. These arguments work without a spatially integrable total energy.

## 3. A periodic witness from eight sites

Take $M\ge1$. Fix a smooth divergence-free vector field $p$ supported on the closed unit ball with that entire ball as its support, for example the curl of $(0,0,\exp(-1/(1-|y|^2)))$ inside it, zero outside. Use three distinct relative radii $r_1=1/8$, $r_2=1/6$, $r_3=1/4$. In the frame of a site with label $\ell\in\{0,1\}$ use the marker
$$
 g_{\ell,\alpha}(y)=\frac{M}{R}\sum_{j=1}^3
 \left(1+\alpha\ell\,{\bf 1}_{j=1}\right)
 p\!\left(\frac{y-7R e_j}{r_jR}\right),\qquad 0\le\alpha\le1 .
 \tag{2}
$$
Its three support balls are disjoint and lie strictly between radii $6R$ and $8R$. It satisfies all the bounds in [the lemma](localization.md), uniformly in $\alpha$. Every compact solenoidal site datum has zero integral, by integrating $\operatorname{div}(x_j u)$ componentwise. The truncated core and markers have disjoint supports.

Choose $R$ by that lemma. Work initially with a periodic array of side $D=64R$ and eight sites at $(D/2)j$, $j\in\{0,1\}^3$ modulo the period, all with identity frame. Label the site at zero by 1, the others by 0. Choose a fixed small nonzero real $b\in X_+$. Define a family of parameters $b_i=\theta\,\ell_i b$ for $0\le\theta\le1$. The endpoint solutions are denoted by $U$ at $\theta=0$ and $V$ at $\theta=1$.

Start with $\alpha=0$. The physical initial field is invariant under all three half-period translations, since the labels do not affect the field. The solution $U$ is invariant under all three: the data and parameter assignments are unchanged. The trajectory $V$ cannot have all these symmetries: translating by a half-period permutes its parameters, yet by (10) in the localization proof the trajectory determines the parameter at each fixed center. In this comparison the centers and frames are fixed and the markers are identical. Choose a time $0<t_*<1$ when a symmetry is broken. Indeed if all symmetries held for all interior times, continuity at the endpoint would give them there as well.

Use cell-normalized Fourier coefficients $\widehat u_k$. Half-period invariance along coordinate $j$ kills every mode with $k_j$ odd. The arithmetic identity
$$
 |k|^2\pmod4=\#\{j:k_j\text{ is odd}\},\qquad k\in\mathbb Z^3
 \tag{2a}
$$
uses least nonnegative residue. It follows because squares are 0 or 1 modulo 4 and there are only three coordinates. Thus no sphere of fixed $|k|^2$ contains both an all-even vector and a vector with an odd coordinate.

Take a nonzero coefficient of $V(t_*)$ with an odd coordinate and put $n=|k|^2$. Choose $0\le\phi\le1$ smooth, radial, one at radius $2\pi\sqrt n/D$, supported in an open annulus isolating this radius from all other lattice radii. For example one may choose the annulus where $|(D|\xi|/(2\pi))^2-n|<1/3$. In the periodic ensemble obtained by uniform spatial phase and a uniform orthogonal transformation, the filter observables are unchanged by orientation and average to cell means by phase. We obtain
$$
 E_\phi^U(t)=D_\phi^U(t)=0,\qquad
 E_\phi^V(0)=0,\qquad
 E_\phi^V(t_*)=\tfrac12\sum_{|k|^2=n}|\widehat V_k(t_*)|^2=:d>0 .
 \tag{3}
$$
By (1), $I_\phi^U(t_*)=0$ and $I_\phi^V(t_*)\ge d$. In particular the effect is not an unmeasured phase change.

At $\alpha=0$ the second assignment uses a distinguished site invisible in the initial datum. A deterministic equivariant map of that datum could not break its exact symmetries. **This is only the limiting witness.** For $\alpha>0$ the labels are visible on inspection of the first marker amplitude. The localization lemma gives continuity of velocities at positive times as $\alpha\to0$ and continuity of the initial data locally in $L^2$. Equation (1) and dominated convergence then give convergence of both observables to (3) and its transfer consequence. Both solutions at each positive $\alpha$ still have exactly the same initial field as each other.

## 4. Random blocks, recoverability and spatial mixing

A single globally rotated periodic box can have a hidden orientation invariant under translations. We next remove that global random variable. Put $v_3=4\pi/3$ and choose a block size $S\gg D$. Take a homogeneous Poisson process of intensity $\lambda_S=(27v_3 S^3)^{-1}$ in $\mathbb R^3$. Retain a point if it has no other point within $3S$. Use the radius-$S$ balls about retained points. These balls are disjoint with mutual distance at least $S$. Give each candidate independent marks, an orthogonal matrix $O$ of Haar law on $O(3)$ and a uniform phase $z$ in $[0,D)^3$, independent of the process. Retention ignores the marks.

In a retained ball centered at $y$ put a copy of the periodic sites at
$$
 x=y+O\big((D/2)j-z\big),\qquad j\in\mathbb Z^3,\qquad |x-y|\le S-8R .
$$
Assign frame $O$ and label 1 exactly when all three entries of $j$ are even. Use the core and markers (2) with a common $\alpha>0$, then the common assignment rule $b_i=\theta\,\ell_i b$. No velocity field is cut across a block boundary: only the **list of initial sites** is restricted. Every site support fits inside a ball by construction, all separations satisfy the lemma, and the entire configuration evolves by a single coupled equation on $\mathbb R^3$.

The initial field at any set is determined by the marked process within distance $4S$ of the set. Thus initial fields on sets at distance greater than $8S$ are independent. The full path is a translation-equivariant measurable function of the marked process. This gives spatial mixing even though the evolution has nonlocal pressure. Indeed events of the process can be approximated in probability by events on bounded regions by conditional expectation on growing regions. The local approximants become independent after a sufficiently large translation. Pass to the limit and apply to preimages of path events. Isotropy follows by acting on all frames and rotating or reflecting the point process. These laws have no uniform-in-space random branch choice.

For fixed $\alpha>0$, the **initial field alone** recovers all the information used by each assignment. The sites are precisely the points of essential unboundedness in every neighborhood (the nonzero homogeneous singularity), a locally finite closed set. In each annulus between radii $6R$ and $8R$ the supports of the three bumps identify three directions in order by their distinct radii. Their centers therefore recover $O$, even for a reflected frame. The $L^2$ norm on the first bump recovers the label since $\alpha>0$. No sites from another ball can interfere. This reading is measurable from local $L^2$ equivalence classes: essential boundedness on rational balls is a countable test by measuring the sets where $|u|>m$ for integer $m$; the complement of the union of bounded balls determines the singular set. Enumerate its separated points in bounded boxes. The essential supports of the annular restrictions are obtained by deleting all rational open balls of zero integral of $|u|^2$. Alternatively, in each frame-free centered annulus the template map from $O(3)\times\{0,1\}$ into $L^2$ is continuous and injective on a compact domain, so its inverse on the image is continuous. Rotating or translating the field transforms the recovered configuration accordingly. The block boundaries and rejected seeds need never be inferred. Thus at each fixed $\theta$ the solution is a deterministic spatially equivariant function of the initial field on this class.

For each time the deterministic bounds of the lemma and stationarity under space translations give finite second moments per unit volume, by averaging over a unit ball. The strong local trace and the same uniform bounds give mean-square convergence at the origin to the initial random field. Point evaluation at zero time can use any canonical precise representative away from singular points, which have probability zero at a fixed location. At positive times the fields have uniformly bounded spatial derivatives at each fixed time. The velocity mean vanishes by isotropy.

## 5. Passing the periodic difference to mixing ensembles

The intensity of retained points is $\lambda_S e^{-1}$: under insertion of a candidate, the other points must leave a ball of volume $27v_3 S^3$ empty. This is the Poisson expectation formula, e.g. [Last and Penrose, Theorem 4.1](https://stoch.math.kit.edu/img/Last/lastpenrose2017.pdf#page=39). Since occupied balls are disjoint, the probability of being inside one is the positive constant
$$
 p_*=\lambda_S e^{-1}v_3 S^3=1/(27e).
$$
The probability that zero lies in a shell of fixed thickness $L$ around any ball boundary is at most $\lambda_S e^{-1}v_3[(S+L)^3-(S-L)^3]$ for $S>L$. It tends to zero. This remains true for $L=\sqrt S+8R$ at fixed $R$.

If zero is well inside a block, the marked configuration agrees out to radius $\sqrt S$ with one full periodic configuration. Its phase is uniform even conditionally on the block geometry and orientation, by the independent uniform phase mark. If zero is well outside every block, the configuration agrees to that radius with the empty one. By §7 of [the lemma](localization.md), for each fixed positive time the fields converge on any compact neighborhood to the corresponding comparison fields, uniformly in these cases. This statement is comparison with the periodic or empty fields at the **current marks**; it requires no almost sure convergence of the point processes as $S$ varies.

At time zero the initial fields agree locally outright. For $Ju$ and $\nabla Ju$, first truncate the convolution to a large ball. The rest is uniformly small by rapid kernel decay and the uniform local energy bound. This works also at zero and uniformly bounds the second moments needed in (1) over all $0\le t\le1$. Consequently, for each fixed $\alpha$ and each endpoint map,
$$
 E_{\phi,S}(t)\to p_* E_{\phi,\mathrm{per}}(t),\qquad
 D_{\phi,S}(t)\to p_* D_{\phi,\mathrm{per}}(t),\qquad
 I_{\phi,S}(t_*)\to p_* I_{\phi,\mathrm{per}}(t_*)
 \tag{4}
$$
as $S\to\infty$. The last assertion follows from (1) and dominated convergence. These are limits of observables, not an appeal to preservation of mixing under weak limits.

By (3) and continuity first choose $\alpha>0$ sufficiently small, then **finite** $S$ sufficiently large. For any given $\eta>0$ we can achieve
$$
 E_{\phi,S}^{U}(t_*)<\eta,\quad |I_{\phi,S}^{U}(t_*)|<\eta,\quad
 E_{\phi,S}^{V}(t_*)>p_*d/2,\quad I_{\phi,S}^{V}(t_*)>p_*d/2 .
 \tag{5}
$$
For a concrete strict gap one may always use $\min(\eta,p_*d/4)$ in place of $\eta$. The two fields come from the identical initial random variable on the same probability space. As $\theta$ ranges over $[0,1]$, the change of the map in (2) of the localization lemma is bounded by $C|\Delta\theta|\|b\|_{H^3}$, and the uniform contraction gives continuous dependence. Thus each observable separately takes an interval of values by (1) and dominated convergence. Any prediction using only that common initial law, time, force and viscosity has worst-case absolute error at least half the gap for each observable.

## 6. Spectral density, longitudinal correlations and scale

For precision, the spatial covariance at a positive time is the Fourier transform of a finite matrix spectral measure by the positive-definite function theorem. We use the convention that half its trace integrated over all frequencies equals the mean kinetic energy per unit volume. By Plancherel in the covariance identity, $E_\phi$ integrates $\phi^2$ against this scalar measure. The spectrum here is absolutely continuous, as can be seen directly. For a component at the origin take its conditional expectations on the marked Poisson process in growing bounded balls and center them. Their translates are independent at distances beyond twice the respective radii, so their covariance functions have compact support. They are continuous: translations act strongly continuously on Poisson $L^2$, first on bounded functions of counts in boxes with negligible boundaries by the symmetric difference volume bound, then by density. These covariance functions are integrable, hence their spectral measures have densities. The conditional expectations converge in $L^2$. For centered observables $f,g$ with spectral measures $\sigma_f,\sigma_g$ of their translates, the joint positive matrix measure implies
$$
 \|\sigma_f-\sigma_g\|_{\rm TV}
 \le \|f-g\|_2(\|f\|_2+\|g\|_2).
$$
Indeed polarize the difference into cross measures with $f-g$ and sum Cauchy–Schwarz over a measurable partition. Absolute continuity passes in total variation. The radial pushforward also has a density by polar coordinates. This argument gives an integrable density without asserting smoothness or a quantitative decorrelation rate.

At time $t_*$ the trace correlations cannot coincide everywhere by (5). In an isotropic reflection-invariant incompressible field the covariance tensor at nonzero separation $r$ has a longitudinal coefficient $L(r)$ and a transverse coefficient $N(r)$. Taking the divergence in the separation gives $L'(r)+2(L(r)-N(r))/r=0$. Differentiation is legitimate by positive-time smooth bounds. Hence the trace is $3L+rL'$, so the two longitudinal correlations must differ somewhere. The integrated nonlinear transfer difference is measured by (1) itself. There must also be a difference for at least one smooth low-pass weight. Indeed choose a smooth nonincreasing radial multiplier $h$ equal to one near zero, vanishing at high frequencies and strictly positive with derivative bounded strictly below zero on the closed annulus supporting $\phi$. For sufficiently small $\gamma>0$ the nonincreasing weights $h^2$ and $h^2+\gamma\phi^2$ both have smooth compactly supported square roots (the roots coincide off the annulus). Define their cumulative inputs by (1). All three terms in that balance are linear in the squared multiplier by the covariance identity. Their input difference within each law is therefore $\gamma I_\phi$. The low-pass balance is valid also at frequency zero: $JP\operatorname{div}$ for a low-pass multiplier equal to one near zero has an integrable kernel with $O((1+|x|)^{-4})$ decay. For instance apply the Newtonian Hessian to the derivative of the Schwartz kernel, using its zero integral to gain the extra inverse power at infinity.

For the Reynolds number use the marker construction explicitly. The uniform phase in each retained ball gives expected site count $8v_3(S-8R)^3/D^3$. Each site's initial energy in squared-norm units is at least $M^2 R\,r_2^3\|p\|_2^2$ from its second bump alone. By disjoint supports and the intensity formula, for $S\ge16R$,
$$
 \mathbb E|u(0,0)|^2\ \ge\
 \lambda_S e^{-1}\frac{8v_3(S-8R)^3}{(64R)^3}
 M^2 R\,r_2^3\|p\|_2^2
 \ \ge\ \frac{p_* r_2^3\|p\|_2^2}{64^3}\frac{M^2}{R^2}.
$$
Choose $M$ as large as needed **before** choosing $R$. For any viscosity $\nu>0$ and desired physical reference length $L_0>0$, take $\kappa=R/L_0$ and use $u_{\rm phys}(t,x)=\nu\kappa u(\nu\kappa^2t,\kappa x)$. Then $L_0\sqrt{\mathbb E|u_{\rm phys}(0,0)|^2}/\nu$ equals $R\sqrt{\mathbb E|u(0,0)|^2}$. The time and filter rescale to $t_*/(\nu\kappa^2)$ and $\phi(\xi/\kappa)$, and both observables scale by $(\nu\kappa)^2$. One may adjust the tolerance accordingly. The size of the spectral gap relative to total energy need not be bounded below as the prescribed Reynolds number increases.

## 7. Two different smooth-start consequences

Fix one mixing example with strict gaps from (5) and return to viscosity one. Couple $U,V$ using the identical decorated configuration. The proof of the localization lemma gives, for $0<s\le1/2$ with constants uniform in the realization at fixed $R,M$,
$$
 \|U(s)-V(s)\|_{2,R}\lesssim s^{1/4+\delta},\qquad
 \|U(s)-V(s)\|_{3,R}\lesssim s^\delta,\qquad
 \|V(s)\|_{3,R}\lesssim(1+|\log s|)^{1/3}.
 \tag{6}
$$
Indeed the heat term cancels, and the differences in the input tensors and in $w$ have the factor $s^\delta$ in the scaled norms, even for different $b_i$ (the input bounds preceding the terminal map do not use parameter equality). Apply (4) of the lemma and scaled Sobolev embedding. For the last estimate the correction is bounded in local $L^3$ by the same scaling, and the heat evolution near a singular site is bounded by $C_{R,M}/(|x-x_i|+\sqrt s)$ plus a bounded term. This follows by splitting the Gaussian integral at half the distance to the site and using the separated tails for other sites. Cubic integration over a ball gives the logarithm.

**Smooth, spatially mixing data with near agreement.** Start the paths at time $s$ and observe them at elapsed time $t_*$ with $s+t_*<1$. Each shifted initial law is spatially mixing and supported on smooth bounded fields with bounded derivatives at fixed $s$. The coupled initial fields converge to each other in the uniform local norms in (6), and the energy and transfer gaps tend to the original positive gaps. For the transfer use (1), strong local trace and the uniform filtered bounds. This rules out uniform stability on this collection for these input metrics, including mean-square distance per unit volume under the coupling. These initial laws generally differ.

**Smooth data with exact equality to any prescribed finite moment order.** This first interpolation step retains homogeneity and isotropy. A separate [pasting argument](smooth.md) restores spatial mixing and finite initial dependence. For an arbitrary integer $N\ge2$, let $L_s=1+|\log s|$, $B_s=s^{-\delta/2}$ and
$$
 x_i=i/((N+1)L_s),\qquad y_j=j B_s/(N+1),\qquad 0\le i,j\le N.
$$
Use the random grid fields $a_{ij}=x_i V(s)+y_j(U(s)-V(s))$ with the coupling just specified. Their $L^3_{\rm uloc}$ norms tend uniformly to zero by (6), since $R\ge2$. For fixed $s$ they are smooth with uniformly bounded derivatives. They generate smooth paths on $[0,t_*]$ with uniformly bounded local energy norms, by the small-data estimate below.

Let $\ell_i,m_j$ be the cardinal polynomials of the two grids. Write
$$
 c_{ij}=\ell_i(1)[m_j(1)-m_j(0)],\qquad
 m_c=\sum c_{ij}^+=\sum c_{ij}^- ,
$$
where $c=c^+-c^-$ pointwise. Tensor interpolation on the plane $(x,y)\mapsto x V(s)+y(U(s)-V(s))$ gives
$$
 P(U(s))-P(V(s))=\sum c_{ij}P(a_{ij})
$$
for every product $P$ of at most $N$ linear observations, including arbitrary coordinate evaluations. Constants give equality of masses. Rescale each variable to the fixed nodes $i/(N+1)$; then $|\ell_i(1)|=O_N(L_s^N)$ and $|m_j(1)-m_j(0)|=O_N(B_s^{-1})$ by the mean value theorem. Hence $m_c\to0$ for fixed $N$.

Denote the law of a field by $\mathcal D$. Use the two probability measures
$$
 \frac{\mathcal D(U(s))+\sum c_{ij}^-\mathcal D(a_{ij})}{1+m_c},\qquad
 \frac{\mathcal D(V(s))+\sum c_{ij}^+\mathcal D(a_{ij})}{1+m_c}.
$$
The equality of initial moment tensors through order $N$ follows by taking expectation. Evolve the shifted and grid data as above. Since $E_\phi$ and $I_\phi$ are linear in the path law and uniformly bounded for all these components, both gaps converge to the original gaps for each $N$. Choose $s$ separately for every $N$ to retain at least half of each fixed gap at the same filter and elapsed time. The initial mean square speed tends to that of the rough law, so a strict Reynolds lower bound may be retained by allowing slack. There is no common bound on higher initial derivatives. This uses the interpolation principle of [issue 640](https://github.com/DTitovAI/physics-commons-research/blob/d2d585b9a8726e45b908bf4316f7a6f97346462d/pc-714-periodic-stresses/statistics.md) after the new spectral separation.

**Small-data estimate used here.** For $t\le1$, heat evolution from $L^3_{\rm uloc}$ to $L^6_{\rm uloc}$ costs $Ct^{-1/4}$ and the projected derivative heat kernel from $L^3_{\rm uloc}$ to $L^6_{\rm uloc}$ costs $Ct^{-3/4}$. To see the latter, on each unit ball use ordinary Young with the $L^{6/5}$ kernel on input within distance 3, and on the remainder sum the $O(|x|^{-4})$ kernel bound over unit cubes; the Gaussian estimate is analogous. For the same kernel into $L^3_{\rm uloc}$ use $Ct^{-1/2}$. Thus in the norm $\sup_{0<t\le t_*}t^{1/4}\|u(t)\|_{6,1}$ the quadratic map costs a fixed constant times the norm squared, by integrating $(t-r)^{-3/4}r^{-1/2}$. Small data give a contraction and the $L^3_{\rm uloc}$ norm stays uniformly bounded by the estimate with exponent $1/2$. For smooth bounded data the weighted quantity vanishes at zero. Local bounded smooth solutions agree with this construction near zero by contraction, and restart away from zero in bounded $L^6_{\rm uloc}$ with a lifespan depending only on the norm, by integrating $(t-r)^{-3/4}$ without a weight. To see smoothing explicitly, the restart norm can include $(t-t_0)^{1/4}\|u(t)\|_\infty$: the heat bound from local $L^6$ is $C(t-t_0)^{-1/4}$, and the bilinear estimate to $L^\infty$ uses one factor in $L^6_{\rm uloc}$ and one in $L^\infty$, with kernel cost $C(t-r)^{-3/4}$. This gives smallness of order $(t-t_0)^{1/4}$ on bounded balls in the restart norm. Spatial Hölder regularity follows for bounded solutions by the $L^1$ kernel translation bound $C\min(t^{-1/2},|h|t^{-1})$ integrated in time. Continue as in §6 of the localization lemma. These solutions and the shifted paths are unique within bounded smooth mild flows on their intervals by the same short-interval contraction.

# Relativistic fermion transport with a continuum Pauli limiter and implicit exchange of energy groups

## 1. Result and variables

For [PC-6703](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6703) consider massless fermions in a prescribed smooth spacelike $3+1$ chart, signature $(-+++)$, a smooth orthonormal tetrad $e_a{}^\mu$ with $e_0$ the fluid velocity, and arbitrary subluminal boosts. Store **four numbers per space-energy cell**. Use coordinate cell volumes and number energy coordinate $y=\epsilon^3/3$, so $dy=\epsilon^2d\epsilon$ for comoving energy $\epsilon$. Set $H=\sqrt{-\det g}$, $l=(1,n)$ with $|n|=1$, $\langle\cdot\rangle=\int_{S^2}(\cdot)\,d\Omega/(4\pi)$ and
$$
W=H e_a{}^t l^a=W_0(1+v\cdot n)>0,\qquad
U=\langle W l f\rangle .
$$
Use center geometry on the time slice and the same normalization for cell representatives. Initial data are realizable in these variables. One can initialize from physical witnesses by averaging occupations first and applying the chosen center geometry. For a unit Eulerian normal $N_\mu=-\alpha\partial_\mu t$, the number-normalized spectral stress in the fluid frame is $\langle ll^T f\rangle$. Contracting its second index with $-N$ gives the Eulerian energy-flux vector expressed in that frame. Multiply by $H/\alpha$ to get $U$. Thus one first removes any supplied spectral normalization, transforms the Eulerian four-vector to the fluid tetrad and applies this factor. Invert these steps on output. This uses spectra at fixed **comoving** energy. Grouping instead by Eulerian energy would require direction-dependent remapping.

**Claim.** Under the streaming step restriction in Section 4 and the collision hypotheses in Section 6, the algorithm preserves the full continuum Pauli domain at each step, including at the boundary. Every output has a single occupation $0\le f\le1$ supplying its zeroth through third comoving angular moments. The first component is conservative up to boundary fluxes and true number sources. Streaming is second-order consistent on smooth resolved interior states under the conditions below. The implicit collision option handles nonlinear inelastic redistribution without a collision timestep bound. With first-order splitting the combined method is first order in time. These are invariant-domain and consistency statements, not a general convergence theorem for discontinuous solutions or a claim that a two-moment closure is kinetically exact.

## 2. A bounded quadratic closure and a scalar limiter test

Write $(m,j)=U/W_0$. The continuum domain $\mathcal D(W)$ is exactly
$$
0\le m\le1,\quad
P(h)=[(h-m)^2+m(1-m)]^2-
 |j-(h^2-2h^3/3)v|^2\ge0\quad(0\le h\le1). \tag{1}
$$
This is the criterion of [my #373](https://github.com/OpenRSI-Foundation/physics-commons/issues/373). Indeed the support of the range of the moment map in direction $(-t,e)$, $|e|=1$, is the integral of $(1+v\cdot n)(e\cdot n-t)_+$. At $t=1-2h$ this equals $h^2+(h^2-2h^3/3)e\cdot v$. Maximizing the resulting inequality over $e$ gives (1) since the right radius before squaring is nonnegative. The supports outside $[-1,1]$ follow from the endpoint and mass conditions. The range is compact convex by weak-star compactness. At $m=0,1$ use $f=0,1$ respectively. At another boundary state a vanishing $P(h)$ identifies a filled cap $e\cdot n\ge1-2h$, with $e$ the normalized vector inside the norm in (1), by equality in the support calculation.

For interior data take the unique minimizer of $\langle W f^2/2\rangle$ at the given moments with the two box constraints. It has the form
$$
 f_\theta(n)=[\theta\cdot l]_0^1,\qquad [z]_0^1=\min(1,\max(0,z)).
$$
Indeed minimize $\langle W\Phi(\theta\cdot l)\rangle-\theta\cdot U$ where $\Phi'=[\cdot]_0^1,\ \Phi(0)=0$. The function $\Phi$ differs from the positive part by at most $1/2$, so the strict support margin on the compact unit sphere of dual directions gives coercivity. Its gradient vanishes exactly at the required moments. Pointwise projection minimizes the primal Lagrangian and strict convexity gives uniqueness of the occupation. The unsaturated angular strip is open and nonempty for interior data, and the dual Jacobian there is
$$
G=\langle W ll^T\mathbf1_{0<\theta\cdot l<1}\rangle\succ0.
$$
A nonzero linear form cannot vanish on that strip. The parameters are unique since any two minimizing occupations agree there. In a spatial direction with coefficient $A$, the flux derivative in dual coordinates is the same symmetric matrix with $A$ in place of $W$. All generalized speeds lie between the extrema of $A/W$ by the Rayleigh quotient. This closure differs from the constant-plus-cap interpolation in #373. No Fermi–Dirac thermodynamic entropy extremum is asserted for the quadratic choice.

**Cost of evaluation.** Align the polar axis $e$ with $\theta_{\rm space}$ and write $\mu=e\cdot n$. On up to three subintervals $f$ is affine. Compute $a_k=\int_{-1}^1\mu^k f(\mu)\,d\mu/2$, $0\le k\le3$, by polynomial antiderivatives. With $P_\perp=I-ee^T$ the moments are
$$
a_0,\quad a_1 e,\quad a_2 ee^T+(a_0-a_2)P_\perp/2,\quad
a_3 e^{\otimes3}+\tfrac{a_1-a_3}{2}\operatorname{sym}_3(e\otimes P_\perp)
$$
where the last sum has three placements, no division. These formulas also give the Newton matrix by using the strip indicator. Try the unrestricted affine solve first. If clipping is necessary use a damped four-variable solve, with a convex gradient step available as fallback (the gradient is globally Lipschitz with constant at most $2\langle W\rangle$). The boundary cap is treated directly. Equation (1) needs only the extrema of a polynomial of degree at most six or an interval subdivision certificate. In particular it tests entire proposed updates without a new closure solve.

## 3. Full streaming geometry

For clarity the conservative equation is derived in the convention of [Cardall, Endeve and Mezzacappa](https://arxiv.org/abs/1305.0037). Use $\nabla_{e_c} e_b=\Gamma^a{}_{bc}e_a$ and $\Lambda^a{}_b=-\Gamma^a{}_{bc}l^c$. By metric compatibility $\Lambda l=(b\cdot n,b+\omega\times n)$ with $b,\omega$ affine in $n$. Along affine geodesic parameter $\sigma$, $dp^a/d\sigma=\epsilon^2(\Lambda l)^a$. Thus $d\epsilon/d\sigma=\epsilon^2 b\cdot n$, $dn/d\sigma=\epsilon(b-(b\cdot n)n+\omega\times n)$. Let $T_i=(\mathbf e_i\times n)\cdot\nabla_{S^2}$ and define
$$
A^j=H e_a{}^j l^a,\qquad B=H b\cdot n,\qquad C=H(\omega+n\times b).
$$
The invariant shell measure is proportional to $H\epsilon\,d^4x\,d\epsilon\,d\Omega$, from the canonical phase volume restricted by the null Hamiltonian. Using this measure and $dy=\epsilon^2 d\epsilon$ gives
$$
\partial_t(W f)+\sum_{j=1}^3\partial_j(A^j f)+\partial_y(3yB f)
  +\sum_i T_i(C_i f)=H\mathcal C[f]. \tag{2}
$$
The collision convention includes the usual comoving energy factor in the affine equation. Each $T_i$ is divergence free. Pair (2) with $l$ and integrate. For the angular term on the right of the evolution equation use $\sum_i\langle(T_i l) C_i f\rangle$ by integration by parts. All streaming terms need degree at most three. Gravity and velocity gradients contribute to both $B$ and $C$. For $f=1$ the streaming left side vanishes by Liouville's identity.

Here are the discrete geometric details. The low step uses the polynomial correction and six rotations of [#3785](https://github.com/OpenRSI-Foundation/physics-commons/issues/3785). We give the formulas to fix precisely what is reused. In a stage with prescribed affine time difference $D_t$ in place of $\partial_t W$, use shared spatial face midpoint geometry, cell-center $B,C$ and
$$
D=D_t+\sum_j(A^j_+-A^j_-)/\Delta x_j,\qquad
B'=B-\langle D+3B\rangle/3 .
$$
Split $D+3B'+\sum_i T_i C_i=R_1+R_2$ into degree one and trace-free degree two on the sphere. Set $C_i'=C_i+T_i(R_1/2+R_2/6)$. Since the spherical Laplacian is $\sum T_i^2$,
$$
D+3B'+\sum_i T_i C_i'=0. \tag{3}
$$
The $B'$ is common to energy faces at a spatial point. The factor 3 is exact even in the first bin since $\Delta_y(3y)/\Delta y=3$. All operations in this correction are linear in $D_t$.

## 4. A low step and an angular witness

Let $k$ denote the timestep. Use $D_t=(W^1-W^0)/k$ and geometry at midtime for the low step. In direction $j$ or $y$, respectively, put $P=A^j$ or $P=3y_{\rm face}B'$ and take a shared scalar $a_P\ge\sup|P|$. Use the moment flux
$$
F^L=\langle l[(P+a_P)f_L+(P-a_P)f_R]/2\rangle .
$$
At $y=0$ take zero flux. Use prescribed admissible exterior occupations or admissible ghost states elsewhere. The boundary convention specifies the full exterior state for this numerical flux.

For $0<\delta\le1$ let $\theta_r=2\arctan(\delta/2)$, $s=\sin\theta_r$, $z=\cos\theta_r$. For axis $i$ multiply the azimuthal frequency-two part of the polynomial $C'_i$ about that axis by $1/z$, leaving the remaining parts unchanged, to obtain $c_i$. In matrix terms that part is its trace-free quadratic on the perpendicular plane. Rotate by $\pm\theta_r$ about the axis with departure rates $(a_i\pm c_i)/(2s)$ where $a_i\ge\|c_i\|_\infty$. The resulting gain-minus-loss operator $L^*$ on densities has $L^*1=-\sum_iT_i C_i'$ since the centered rotation difference has the exact first harmonic derivative and a factor $z$ on the second. Its moment source $G^L=\langle l L^* f\rangle$ has first component zero and spatial part
$$
\sum_i\left[\mathbf e_i\times\langle n c_i f\rangle
 -(\delta a_i/2)(I-\mathbf e_i\mathbf e_i^T)\langle n f\rangle\right].
$$
This follows by rotating the test vector in the gain terms. Use $U^L=U^0+k(-\operatorname{div}_h F^L+G^L)$, where the discrete divergence is the upper minus lower flux per cell width in all four directions.

A sufficient step bound at each cell is
$$
 k\left[\sum_{r=x_1,x_2,x_3,y}\frac{a_{r,+}+a_{r,-}}{\Delta r}
      +\sum_i a_i/s\right]\le\min W^0=W_0^0(1-|v^0|). \tag{4}
$$
Here $a_{r,\pm}$ bound the two face polynomials. This bounds the loss from the same angular value, and all incoming coefficients are nonnegative. On occupations the temporary map from $W^0f$ sends $W^0$ to $W^1$ by (3). In particular the same nonnegative map advances holes and particles. Hence the resulting density divided by $W^1$ is between zero and one pointwise. Taking its moments proves $U^L\in\mathcal D(W^1)$. For first-order consistency of the fallback choose $\delta$ proportional to a dimensionless mesh width on refinement. The low angular viscosity is then first order. No angular grid needs to be stored.
## 5. High update and local conservative acceptance

Use a rectangular mesh. The high candidate uses a centered face flux $\langle l P(f_L+f_R)/2\rangle$ and the exact angular moment source $\sum_i\langle(T_i l) C_i' f\rangle$. Call the resulting right hand sides $L_r$, including the negative divergence. They are evaluated at times $0,k,k/2$ relative to the start of the step. Use (3) separately, with
$$
 D_0=(W^1-W^0)/k,\qquad
 D_1=(4W^{1/2}-3W^0-W^1)/k,\qquad
 D_2=(3W^1-W^0-2W^{1/2})/(2k). \tag{5}
$$
The superscript denotes evaluation time as a fraction of the step. Use the three-stage formula
$$
Y_1=U^0+k L_0(U^0),\quad
Y_2=\tfrac34U^0+\tfrac14(Y_1+kL_1(Y_1)),\quad
Y_3=\tfrac13U^0+\tfrac23(Y_2+kL_2(Y_2)).
$$
For evaluating a new right hand side only, if a predictor is inadmissible in some cell, replace the input to that evaluation there by the half-filled state in its stage geometry. One can also limit from the half-filled state toward it. Keep the unmodified predictor in the linear combinations. In particular the candidate flux and source for the final step are always the averages of the three evaluations with weights $(1,1,4)/6$, denoted $F^H,G^H$. Only these shared fluxes and sources, not an independently clipped $Y_3$, enter the accepted update.

For a filled state (3) gives $L_r=\langle l D_r\rangle$. Inserting (5) shows that each predictor and the final state equal the filled moments for their time slice. Empty states stay empty. This includes time-dependent geometry. The same values of the low and high final moments alone would not guarantee preservation by separate correction factors. The following local rule covers that issue as well.

At cell $i$ let the correction list consist of each face's signed contribution $d_{if}$ to $-k\operatorname{div}_h(F^H-F^L)$, and $d_{i*}=k(G^H-G^L)$. Use positive shares $\gamma_{ir}$ summing to one, for example $1/9$ for eight faces and one source. For each item $r$ find an allowable $\theta_{ir}\in[0,1]$ satisfying
$$
 U^L_i+\theta_{ir} d_{ir}/\gamma_{ir}\in\mathcal D(W_i^1). \tag{6}
$$
Take 1 if possible, otherwise bisect from 0 with (1), retaining the feasible end. On a shared face take the lesser of the two cell factors. At a boundary and for the local source use the single factor. Call these values $\theta_r$. Advance by
$$
 U_i^1=U_i^L+\sum_r\theta_r d_{ir}. \tag{7}
$$
Convexity along the segment allows all decreases. The result is a convex combination, with weights $\gamma_{ir}$, of the states in (6) using the final factors. Thus it is realizable. For a filled or empty cell whose low and high states coincide at that extreme, one must handle the separate factors carefully. When all data including ghosts are filled or all are empty, all the correction items sum to zero, but could otherwise cancel unevenly. In the empty case every flux and source is zero. For the filled case use the following convention, also useful for smooth solutions.

**Full acceptance test.** If all $Y_3$ are admissible, accept all corrections with unit factors directly. This is one Boolean reduction. Otherwise use (6)–(7). This preserves the globally filled state exactly. In either branch each face correction is shared with opposite signs after volume weighting, and the angular source has zero number component. The net change of total discrete number is exactly the accepted boundary flux. This test does not replace local limiting by cellwise projection.

**Accuracy and stability checks.** Assume a uniform refining grid, $k$ comparable to its spacing, smooth coefficients and smooth moment solutions a fixed distance inside the domain with smooth closure tensors in a neighborhood. Use compatible smooth ghost extensions for the truncation estimate. Centered fluxes and the midpoint geometric differences approximate spatial and energy derivatives to second order. With exact stage $\partial_t W$, the geometric projection changes coefficients by $O(\Delta x^2)$ under these assumptions. The errors of the three differences (5) relative to the true time derivatives are
$$
 kW''(0)(1/2,-1,1/8)+O(k^2).
$$
Their weighted first-order sum vanishes. The induced changes of the right hand sides are linear in these errors at fixed stage occupation, with the same leading operator on $W''(0)$ at the three stages since the smooth stage data differ by $O(k)$. Intermediate state errors caused by the correction are $O(k^2)$ with smooth spatial differences, so their changes of subsequent right hand sides are $O(k^2)$ as well. Equivalently, expand the three evaluations through first order about the smooth initial data. The base Runge–Kutta weights sum to one and their weighted times are $1/2$. The additional linear coefficient is $(1/2-1+4/8)/6=0$. This gives local one-step error $O(k^3+k\Delta x^2+k\Delta y^2)$, writing $\Delta x$ for the maximum spatial width. All predictors and the candidate then remain interior for small enough steps, so the full acceptance branch applies. Near saturation there is no uniform second-order claim.

For constant geometry and homogeneous background with pure spatial streaming on a periodic grid, the unlimited linearized centered system has a symmetric Fourier pencil in the $G$ metric on dual variations. Each Fourier frequency magnitude is bounded by $\sum_j\sup|A^j/W|/\Delta x_j$ using Section 2. The polynomial $1+z+z^2/2+z^3/6$ has modulus at most one on $z=i s$, $|s|\le\sqrt3$. Bound (4) suffices. This is a frozen-coefficient check. The preservation proof does not require linearization.

## 6. Inelastic Pauli exchange without a collision step restriction

Fix the new geometry for a split collision step in each spatial cell. Label energy bins by $i$, widths $w_i=\Delta y_i$, and $J_i=\langle f_i\rangle$. Permit arbitrary finite nonnegative frozen emission $e_i$, absorption $a_i$ and isotropic transfer rates $r_{ij}$ from group $i$ to group $j$. Rates are per unit target $y$, with diagonal entries allowed for elastic scattering. Thus
$$
 g_i(J)=e_i+\sum_j w_j r_{ji}J_j,\qquad
 b_i(J)=a_i+\sum_j w_j r_{ij}(1-J_j),\qquad
 \mathcal C_i=(1-f_i)g_i-f_i b_i .
$$
The energy quadrature is part of the model. The rates need not be symmetric. The bath or matter can exchange energy. Starting with the reconstructed streaming occupations $f_i^*$, let $\tau=kH$ and solve
$$
 \widehat f_i(J,n)=\frac{W(n) f_i^*(n)+\tau g_i(J)}
 {W(n)+\tau(g_i(J)+b_i(J))},\qquad
 J_i=\langle\widehat f_i(J,\cdot)\rangle . \tag{8}
$$
Use $U_i^{\rm new}=\langle W l\widehat f_i\rangle$ and close again. For any $J$ in the unit cube, the fractions and their complements are nonnegative. The map of the means is continuous and order-preserving because gains increase and losses decrease with each $J_j$. Iteration from zero and one brackets minimal and maximal fixed points. On summing the implicit equations, exchange cancels in pairs:
$$
 \sum_i w_i\langle W(\widehat f_i-f_i^*)\rangle
 =\tau\sum_i w_i[e_i(1-J_i)-a_i J_i]. \tag{9}
$$
Subtract (9) for the extremal solutions. The left side is nonnegative by order, the right nonpositive, so positivity of $W$ forces equality of the occupations a.e. This proves existence, uniqueness and convergence of the two brackets without a rate restriction. In pure exchange both full and empty data are stationary and total number is conserved. Emission and absorption may physically change an endpoint. Constant group occupations $p_i$ satisfying $r_{ij}p_i(1-p_j)=r_{ji}p_j(1-p_i)$ and balanced emission and absorption are preserved.

**Error control for a nonlinear solver.** Write $\mathcal R_i=W(\tilde f_i-f_i^*)-\tau\mathcal C_i(\tilde f)$ for any proposed bounded occupation. Then
$$
 \sum_i w_i\langle W|\tilde f_i-\widehat f_i|\rangle
 \le \sum_i w_i\langle|\mathcal R_i|\rangle . \tag{10}
$$
Multiply the difference equations by the signs of the errors. For a directed transfer from $(i,n)$ to $(j,n')$, its change in rate is proportional to the change of $f_i(n)(1-f_j(n'))$. If the signs at the two ends agree the contributions cancel. If the source sign exceeds the target sign, the transfer has increased and is multiplied by a negative sign difference. The reverse case works identically, including zero signs. Integrate with weights $w_iw_j$ and both angular measures. Emission and absorption are dissipative in the same test. This proves (10). In particular any proposed means $J$ in (8) give bounded occupations even before convergence. With $\bar J=\langle\widehat f(J)\rangle$ their residual bound is at most
$$
 \tau\sum_{i,j}w_i w_j (r_{ji}+r_{ij}) |J_j-\bar J_j| .
$$
This is also a stopping certificate for an accelerated solve. At finite tolerance the balance error must be reported. Exact conservation in (9) refers to the exact solve.

Only one scalar unknown per energy group is needed. Evaluating the mean map and recovering its four moments are one-dimensional integrations per group. In the polar frame of the clipped affine input, $W$ on a circle is $u+v_\perp\cos\phi$. For $D=W+\tau(g_i+b_i)=a+b\cos\phi$ the azimuthal means of $1/D$ and $\cos\phi/D$ are $1/\sqrt{a^2-b^2}$ and $-b/[\sqrt{a^2-b^2}(a+\sqrt{a^2-b^2})]$. Polynomial division gives the remaining factors of $W$. The sine term vanishes. Split the polar integral at the clipping points. Thus the algorithm does not store a directional mesh. Cost per mean evaluation is linear in the number of nonzero group couplings plus scalar integrals. Bracket convergence need not be fast for very stiff pure exchange. A damped Newton step inside the cube with (10) and bracketing as fallback is possible.

Finally all rates and denominators are bounded for fixed data with $\min W>0$. Equation (8) changes the input by $O(k)$ as $k\to0$, so (9) and its vector counterpart approximate the collision moments to first order in time. The projection to the closure changes no evolved moment. This completes the preservation argument for (2).
### Conditioning the equilibrium mode

A direct Newton solve for the means stalled in a particularly stiff test. There is an exact way to retain the number constraint in the iteration. Set $d_i=J_i-\bar J_i$. Replace the last equation $d_N=0$ by
$$
\mathcal B=\sum_i w_i\left[
\langle W(\widehat f_i(J)-f_i^*)\rangle+W_0d_i-
\tau\{e_i(1-J_i)-a_iJ_i\}\right]=0 .
$$
Indeed, on using the defining fractions and cancelling exchange at $\bar J$,
$$
\mathcal B=\sum_j w_jd_j\left[W_0+\tau(e_j+a_j)
 +\tau\sum_i w_i\{(1-\bar J_i)r_{ji}+\bar J_i r_{ij}\}\right].
$$
All coefficients are positive, so this replacement preserves exactly the roots with the other $N-1$ equations. Normalize the row by $\sum_iw_i[W_0+\tau(e_i+a_i)]$. Its derivative can be evaluated by differentiating only $(W-W_0)\widehat f_i$ in the integral, plus the explicit linear terms. In an unboosted frame with pure exchange the new equation is linear and independent of stiffness. For other cases this is a conditioning device with no promised uniform Newton rate. Still check *all* original residuals.

## 7. Reproducible examples and boundaries of the claim

See [check.py](../check.py) and [output](../checks.txt). The script contains finite kernels, including an actual limited moving-frame step, rather than a general metric interface. The preservation argument uses exact arithmetic. The examples use floating point, derivative-root subdivision with guard bands, direct polynomial tensors and small dense solves. Near a multiple contact one must resolve a doubtful sign with higher precision or fall back to the proven low step with a reliable closure. An arbitrary linear solve tolerance cannot enforce the theorem by itself.

**Closure errors.** For $\mu=n_z$ take a smooth anisotropy $0.42+0.35\mu+0.08P_2(\mu)$, a purely absorbing slab at optical depth 0.2 with unit illumination on one side ($e^{-0.2/\mu}$ for $\mu>0$, zero elsewhere), opposed occupied cones $|\mu|>0.75$, and a single saturated cone $\mu>0.43$ as from a uniformly bright sphere. Use the exact model occupations to generate the input moments by integration, then recover the higher moments from those four numbers alone. The entries are absolute errors of $\langle\mu^2 f\rangle,\langle\mu^3 f\rangle$, without dividing by density, in the fluid frame. The two input weights are $1$ and $1+0.6 n_x+0.6 n_z$.

| Data | Rest second | Rest third | Oblique second | Oblique third |
|---|---:|---:|---:|---:|
| Smooth | .01066667 | 0 | .01150877 | .00414316 |
| Slab | .00464251 | .00622211 | .00302205 | .00478408 |
| Opposed | .10937500 | 0 | .11800165 | .04247849 |
| Single cone | 0 | 0 | 0 | 0 |

Panel orders 24 and 48 agree within $5\times10^{-8}$ in the vector of errors. The opposed case is deliberately adverse. At rest the closure is constant $1/4$ while the true second moment is $(1-0.75^3)/3$. Thus the error is exactly $7/64$ there. The single cone is exact by exposedness. An additional 15 oblique clipped inputs check inversion, including thin unsaturated strips.

**Moving geometry.** Use spatially flat FLRW, $a(t)=e^{0.11t}$, and a fluid tetrad boosted in the $z$ direction with rapidity $\eta=0.53+0.34t$. Then $W=a^3(\cosh\eta+\mu\sinh\eta)$, $B=-(0.11+0.34\mu)W$, $C=-0.34 W n\times\mathbf e_z$. These follow from cosmological redshift and the infinitesimal boost $d\mu/dt=-\eta'(1-\mu^2)$. On a periodic unit spatial box with $2^3$ cells and four bins on $0\le y\le1$, copy the upper exterior occupation. With $t=0.7$, $k=0.001$, $\delta=0.25$, the constant occupations 0, 1 and 0.42 follow their changing geometric moments within $2\times10^{-12}$. A mixture of a cap, a clipped anisotropic input, empty and full cells limits 74 items, with smallest factor about 0.136. A second periodic test uses $4\times2\times4$ spatial cells, one group, constant rapidity 0.2 and no expansion. It limits 67 items and changes the sum of number components by less than $2\times10^{-12}$. Having at least three sites along a streaming direction matters because a centered difference can vanish identically with two.

**Consistency tests.** In the unboosted affine interior a right-moving wave has speed $1/\sqrt3$. Use density $0.5+0.04\cos(2\pi(z-t/\sqrt3))$ with flux equal to its perturbation divided by $\sqrt3$. The centered three-stage specialization at time $1/4$ has maximum density errors $5.90\,10^{-4},1.49\,10^{-4},3.73\,10^{-5},9.32\,10^{-6}$ for $20,40,80,160$ cells with $k=1/(4N)$.

For an independent time-dependent test use the entire streaming step on spatially homogeneous energy-independent data $f=A(t)+D(t)\mu$ starting with $(A,D)=(0.46,0.24)$. Projecting $\partial_t f=\eta'(1-\mu^2)\partial_\mu f$ against $W(1,\mu)$ in the interior closure gives
$$
 D'=-4v\eta'D/[15(1-v^2/3)],\qquad A'=2\eta'D/3-vD'/3,\qquad v=\tanh\eta .
$$
Use this separate two-variable system as reference with classical fourth-order steps at 128 and 256 subdivisions. At $t=0.2$ the moment errors for 8, 16, 32, 64 streaming steps are $3.91\,10^{-7},9.81\,10^{-8},2.46\,10^{-8},6.15\,10^{-9}$, with no limiting. These are comparisons to smooth solutions of the closed equations.

**Energy redistribution.** Three unequal groups with asymmetric exchange, $W=1+0.81\mu$, start with 1, $[0.4+0.7\mu]_0^1$ and 0. At $\tau=0.2,10,10^4$ the modified Newton solve takes 3, 4, 4 steps. At the largest value the three recovered means are approximately $(0.278687,0.495427,0.228859)$. The discrete version of the residual bound following (10) is below $10^{-8}$ in each case, and numerical number imbalance below $10^{-9}$. These measures use the test quadrature. Tests include the stationary endpoints and a nonconstant detailed-balance spectrum with emission and absorption.

This answers the construction question under the stated timestep, rate and regularity assumptions. It permits numerical scalar integrations in the collision solve. Closure bias, exchange-rate modeling and physical validation remain distinct questions. See the [comparison with earlier approaches](../review.md).

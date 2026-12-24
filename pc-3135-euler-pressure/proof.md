# Two-particle and pressure statistics in a smooth large-d Euler ensemble with solution-dependent forcing

## 1. Statement and scope

**Partial result for [PC-3135](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3135).** This is an ensemble-specific partial result on the scaling and the limiting two-particle statistics in PC-3135. Random translations and a common Haar rotation give homogeneity and isotropy. The flow is smooth and nonstationary. It does not meet the turbulence requirement. No inertial range or dissipation anomaly is established.

Take $d=3n+\ell$ with $0\le\ell<3$, rms speed of order $\sqrt d$, initial separation $r\sqrt d$ and fixed observation times. For this constructed ensemble the proof gives mean convergence of normalized inner products of pair displacements, velocities, pressure gradients and accelerations to quantities computed from a self-consistent Gaussian-driven process. The squared separation per coordinate evolves nontrivially. Both mixed terms in (1) contribute to the limiting pressure-gradient statistics.

**Force and cancellation.** The force $f=\gamma(W+\nabla B_*)$ is defined from the solution itself. With $P=\sum_j p_j+\gamma B_*$, each planar block satisfies
$$
f_i-\nabla_iP=-\nabla p_i+\gamma W_i .
$$
The force cancels the entire mixed pressure gradient, both the forward and the transpose terms of (1). The planar core solves unforced 2D Euler independently of the random coupling. The shear still affects the paths through the velocity field and $\gamma W_i$. The mixed pressure is a diagnostic along these paths, with no separate feedback on their acceleration.

The relevance to PC-3135 is a controlled test of a two-particle statistic and of pressure reconstruction in the same high-dimensional limit. A computation can get the paths right while missing a nonzero part of the pressure variance. This test leaves open the requested turbulent mean-field closure of the active Lagrangian pressure interaction under independently specified forcing.

The transfer tests in Sections 4 and 8 are short-time results for fixed thresholds or fixed finite lists of cuts. The third velocity component has no applied force. These properties do not change the scope of the two-particle result.

## 2. An exact Euler flow in every dimension

Use $d=3n+\ell$, $0\le\ell<3$, on Euclidean space. In hidden orthonormal coordinates put $n$ triples $(x_i,y_i,w_i)$ and leave the $\ell$ remaining velocity coordinates zero. Functions in the active variables are $2\pi$ periodic. Use normalized torus averages $\langle\cdot\rangle$. Independently translate each plane by a uniform phase and rotate the whole field, force and pressure together by a Haar orthogonal matrix. This makes their joint law exactly homogeneous and isotropic, also at multiple times. Individual realizations have preferred axes.

Let $(v,p)$ be the usual smooth periodic two-dimensional unforced Euler solution with zero-mean pressure and initial stream function
$$
 \psi=\cos x+\cos(2y)+\alpha\cos(x+2y),\qquad
 \alpha=-1/2,\qquad v(0)=(\psi_y,-\psi_x).
$$
We use this planar solution to construct both the velocity and the force. Write $v^x,v^y$ for components, put $a(y)=g(y)=\sin y$, and fix $\gamma\ne0$. Independently of the rotations and shifts, sample $A_{ij}$ as independent $N(0,1/n)$ for $i\ne j$ and set $A_{ii}=0$. Write $h_i=\sum_j A_{ij}g(y_j)$. Subscripts on planar functions indicate evaluation in cell $i$. Define
$$
 U_i=v_i+\gamma e_x a_i h_i,\qquad
 (\partial_t+U\cdot\nabla)\theta_i=0,\qquad \theta_i(0)=\cos x_i .
$$
The three velocity components are $(U_i^x,U_i^y,\theta_i)$. There is no dependence on the coordinates $w_j$. All fields are smooth at finite $n$ on every fixed time interval, by smooth two-dimensional Euler evolution and transport. The velocity is solenoidal.

Compute a scalar $b$ and a planar vector in each cell by
$$
 (1-\Delta_2)b=2a'\partial_x v^y,\qquad
 W_i=h_i(a_i\partial_x v_i+e_x a'_i v^y_i)
             +e_x a_i[A(g' v^y)]_i .
$$
In particular $b$ has zero horizontal average. Prescribe
$$
 B_*=\sum_i h_i b_i,\qquad
 f=\gamma(W+\nabla B_*),\qquad P=\sum_i p_i+\gamma B_*,
$$
with zero force on every $w$ and spare coordinate. The force uses the solution $v(t)$ through both $W$ and $B_*$. One can evaluate it after the planar solve without computing the high-dimensional trajectories. This order of evaluation does not make it an independently specified force.

Indeed the shear advects neither itself nor a different shear. The planar material derivative is $-\nabla p+\gamma W$. Its mixed divergence is $\gamma\sum_i 2h_i a'_i\partial_x v_i^y$. The zero diagonal and $g''=-g$ give $\Delta B_*=-\operatorname{div}W$. This proves the full Euler equation, the pressure Poisson equation and solenoidality of the constructed force. Explicitly
$$
 \nabla_iP=\nabla p_i+\gamma h_i\nabla b_i+
          \gamma e_y g'_i (A^Tb)_i.                                      \tag{1}
$$
The last term is a derivative in the other cell. In the planar particle equation write $D_i=h_i\nabla b_i+e_y g'_i(A^Tb)_i=\nabla_iB_*$. Then, at every finite $n$,
$$
 f_i-\nabla_iP
 =\gamma(W_i+D_i)-(\nabla p_i+\gamma D_i)
 =-\nabla p_i+\gamma W_i .
$$
Both the forward and the transpose parts of $D_i$ cancel pointwise. This does not set the pressure to zero. The planar core $(v,p)$ evolves by unforced 2D Euler independently of $A$. Its pressure gradient acts on the particles, and the dense shear changes their paths. The mixed gradient is reconstructed along those paths. It supplies no separate interaction to be closed in the reduced acceleration. The force as a whole is solenoidal because $\operatorname{div} W=-\Delta B_*$, even though $W$ and $\nabla B_*$ need not be solenoidal separately.

## 3. Normalization and pressure size

Time is order one, Fourier radii are unscaled, and a fixed physical pair starts a distance $r\sqrt d$ apart for $0<r<\infty$. The total mean square speed divided by $d$ is
$$
 \frac nd\left(\frac{25}8+\frac12+
              \frac{\gamma^2}4(1-1/n)\right).
$$
Here $25/8$ comes from the three planar modes and $1/2$ is the conserved transported variance. The cross term has zero spatial average. The rms speed is of order $\sqrt d$. The mean square force per coordinate stays bounded on fixed time intervals by the displayed formulas, since each matrix row or column has summed variance at most one. There is no time or force amplification with $n$.

Independence of ordered off-diagonal entries and $\langle g^2\rangle=\langle(g')^2\rangle=1/2$ give
$$
 \frac1d E|\nabla P|^2=\frac nd\left[
 \langle|\nabla p|^2\rangle+
 \frac{\gamma^2(1-1/n)}2
       \{\langle|\nabla b|^2\rangle+\langle b^2\rangle\}\right].
$$
At time zero,
$$
 b=\cos(x-y)/3+(1+\alpha)\cos(x+y)/3+\alpha\cos(x+3y)/11 .
$$
Thus both dense contributions are present in the pressure observable at time zero.

For a pair increment $\delta$ at time zero, multiply each summand in the one-point Fourier energy by $2(1-e^{-r^2 K^2/2})$ in the limit, with $K^2=|k|^2$ for core modes and $K^2=|k|^2+1$ for $b_k$ times a remote sine or cosine. This follows from uniform spherical projections of the separation, or from Section 5. In particular the returning term alone contributes
$$
 \frac{\gamma^2}3\sum_k |b_k(0)|^2(1-e^{-r^2(|k|^2+1)/2})>0
$$
to the normalized relative pressure variance. The two dense terms are orthogonal in this calculation because $A_{ij}$ and $A_{ji}$ are independent. For any spatial shift, the solenoidal force increment is orthogonal in spatial average to the gradient increment by integration by parts. Hence
$$
 d^{-1} E|\delta\dot u(0)|^2
  =d^{-1} E(|\delta f(0)|^2+|\delta\nabla P(0)|^2),
$$
where the dot is material. This is a squared-norm identity for the full solenoidal force and the full gradient. Dropping the gradient while holding the force fixed would change the acceleration, since that force still contains $\gamma D_i$. The identity is consistent with the pointwise cancellation in Section 2 and cannot demonstrate an autonomous dynamical effect of the mixed pressure. The one-cell and two-cell terms in (1) exhaust the pressure.

## 4. Nonlinear transfer test

The core transfers energy across radii even before adding the network. In the $(1,2)$ mode the part of $v\cdot\nabla v$ from the other two modes is $(-2,-1)\sin(x+2y)$. The instantaneous kinetic energy derivative of that real mode is $-3\alpha/2=3/4$. Pressure is orthogonal to that mode.

There is also an unforced transfer that uses the dense coupling. Let $\Pi_{m+1}$ project onto modes with nonzero frequencies in precisely $m+1$ cells. For every fixed $m\ge1$, $n>m$,
$$
 E\|\Pi_{m+1}\theta_i(t)\|_2^2 =
 t^{2m}\frac{\gamma^{2m}}{2^{m+1}}
 \frac{\binom{2m}m}{4^m}\frac{\binom{n-1}m}{n^m}
 +O_m(t^{2m+1}) .                                                       \tag{2}
$$
The remainder is uniform in $n$ for $0\le t\le1$. The coefficient tends to a strictly positive number, with $\binom{n-1}m/n^m$ replaced by $1/m!$. The radii are at least $\sqrt{m+1}$. This proves transfer to arbitrarily high fixed thresholds with positive limiting lower bounds at sufficiently small fixed times depending on the threshold.

To see this, each transport differentiation can introduce at most one cell. At minimal order every action has to be a shear bringing in a new cell. New factors $g(y_j)$ cannot be differentiated by another horizontal shear. Thus the projected degree-$m$ Taylor coefficient is
$$
 (-\gamma)^m a_i^m \partial_x^m\cos x_i
 \sum_{|J|=m,\ i\notin J}\ \prod_{j\in J} A_{ij}g(y_j).
$$
The $m!$ orders cancel the factorial. Distinct subsets are orthogonal and the squared sine moment is $\binom{2m}m/4^m$.

For uniformity, insert the time Taylor polynomial through degree $m$ into the transport equation. Its defect is $t^m$ times a finite sum of bounded smooth factors and at most $m+1$ matrix factors, summed on connected index graphs rooted at $i$. The smooth bounds only use fixed planar derivatives and time Taylor remainders of $v$. At each differentiation only variables already present can be differentiated, so the number of graph patterns is bounded in terms of $m$. In a squared norm with $2p$ matrix factors, each nonzero Gaussian pairing leaves at most $p$ distinct edges and hence at most $p$ free vertices besides the common root. The factor $n^{-p}$ absorbs their sums. Odd moments vanish. The $L^2$ transport estimate by volume preservation now gives rms field error $O_m(t^{m+1})$, proving (2). This is a finite-order transfer result, with no uniform claim as $m$ increases.

## 5. Closed two-particle process

Use lifts to Euclidean space and periodic coefficients. Take a uniform planar $S$ and an independent standard three-dimensional Gaussian $G$. Initial triples of the two particles have planar coordinates $S,S+r G_{xy}$ and third coordinates $0,rG_w$. Denote the planes by $Z^\beta=(X^\beta,Y^\beta)$ for $\beta=1,2$. Use the same draw of the following centered Gaussian pair of inputs, independent of $(S,G)$, with covariance set self-consistently:
$$
 \dot Z^\beta=v(t,Z^\beta)+\gamma e_x a(Y^\beta)H^\beta(t),\qquad
 E H^\beta(t)H^\eta(s)= E g(Y^\beta(t))g(Y^\eta(s)).                    \tag{3}
$$
The third velocities are constant $\cos X^\beta(0)$ along their respective paths. Independently of $S,G,H$ generate another centered Gaussian pair $J$ with
$$
 E J^\beta(t)J^\eta(s)= E b(t,Z^\beta(t))b(s,Z^\eta(s)).
$$
Then the planar pressure gradients have representatives
$$
 \nabla p(t,Z^\beta)+\gamma H^\beta\nabla b(t,Z^\beta)
          +\gamma e_y g'(Y^\beta)J^\beta .
$$
The third pressure components vanish. Equation (3) evolves the planar tags using $H$ alone as random input. The returning field $J$ is needed to reconstruct the pressure observable, even though it drops out of the acceleration. Thus a path-only test would miss an error from omitting $J$ in the pressure. The strictly positive time-zero variance in Section 3 gives a quantitative check for $r>0$. To recover the forces, add the material acceleration to the pressure gradient. In $W$, the input $A(g'v^y)$ is represented jointly by $\dot H$, since differentiating the feature $g(Y)$ gives $g'(Y)v^y(t,Z)$. Equivalently use Gaussian inputs on the two features and their full covariance kernel. The derivative is in mean square.

For vectors formed from separation, displacement, velocities, pressure gradients, forces and accelerations at fixed times, the limiting normalized inner product is **one third of the expected inner product of the corresponding triples**. Absolute positions use the initial first particle as origin and displacements on the lift. This specifies finite-particle statistics without a hierarchy. For example the squared separation per coordinate starts at $r^2$ and equals
$$
 r^2+t^2 E|V^2(0)-V^1(0)|^2/3+o(t^2),
$$
where $V^\beta$ is the representative triple velocity. The coefficient is strictly positive. The initial difference has zero cross term with the displacement at any time because conditional on $G,H$ either planar marginal is uniform by area preservation and all spatial velocity means are zero. The squared relative velocity change per coordinate divided by $t^2$ tends as $t\downarrow0$ to the relative acceleration variance in Section 3. All limits here may be taken with $n\to\infty$ first by (3) and mean-square continuity.

For fixed physical endpoints the Haar rotation gives the hidden initial difference $r\sqrt d\,G_{\rm all}/|G_{\rm all}|$ with independent standard entries before normalization. Replacing the normalizing factor by one has vanishing rms cost per coordinate. The remaining rotation is uniform about this difference. In particular the Gram law also fixes the limiting Gaussian projections onto finitely many fixed transverse axes, using the transverse Gram matrix after projecting out the initial direction. This last observation follows by orthonormalizing finitely many independent Gaussian vectors. The Gram statistic itself is sufficient here.

## 6. Well-posedness of (3)

Given a driver, solve the planar ODE. The next Gaussian driver is constructed with covariance of the resulting features. Couple any two input drivers jointly Gaussian, using shared independent $S,G$ for the trajectories. Couple the next two by the joint second moments of both sets of features. This is possible by positivity of a Gram kernel. In particular their squared $L^2$ distance at a given time is the squared $L^2$ difference of the two features. Feature paths are Lipschitz in time with a deterministic bound because $\dot Y=v^y$. Thus the output Gaussian processes have continuous versions and uniformly bounded pointwise variances.

On $[0,T]$, Gronwall bounds the pathwise trajectory difference at $t$ by
$$
 C_T\exp(C_T\int_0^T |H(s)|\,ds)
       \int_0^t |H(s)-\widetilde H(s)|\,ds .
$$
The exponential has bounded moments by Jensen and the pointwise Gaussian bound. Use Hölder and the Gaussian fourth moment of the difference to obtain an $L^2$ bound $C'_T\int_0^t\|H(s)-\widetilde H(s)\|_2 ds$. Iteration starting at zero gives summable factorial bounds on successive distances. The successive Gaussian couplings can be glued along their common marginals by Gaussian conditional sampling. This gives a limit in uniform-in-time mean square, whose covariance is fixed by continuity. Applying the iterated bound to two fixed laws gives uniqueness. The same comparison works with an added input error tending to zero in integrated fourth norm. In particular it applies to clipping, time sampling and independent small Gaussian errors in a discretized fixed point.

## 7. Convergence, including the transpose

Write $|x|_n^2=n^{-1}\sum_i |x_i|^2$. We prove the announced Gram convergence at any finite set of times.

**Regularized finite grid.** Restore the Gaussian diagonal temporarily. Fix a finite time mesh containing the observations. At each grid time and for each tag query the same matrix with the column
$$
 X_{\cdot j}=g(Y_{\cdot j})+\epsilon\zeta_{\cdot j},
$$
with fresh independent standard normal entries in $\zeta$, $\epsilon>0$. Use the response $H_{\cdot j}=A X_{\cdot j}$ clipped to $[-M,M]$ and held constant during that step. Integrate the local ODE exactly with this input and with the time-dependent planar $v$. With the input fixed the local flow preserves area. This feature of the update matters. Use independent Gaussian initial differences without spherical normalization for the regularized arrays.

For previously queried columns $X$ with outputs $H$, the conditional matrix has law
$$
 H(X^TX)^{-1}X^T+A_0(I-\Pi_X),\qquad
 \Pi_X=X(X^TX)^{-1}X^T ,
$$
where $A_0$ is fresh with independent $N(0,1/n)$ entries. This is rowwise Gaussian conditioning. It holds sequentially because each query is measurable from previous answers and independent initial data and seeds. For a new column $x$, the answer is the regression $H(X^TX)^{-1}X^Tx$ plus an independent normal vector of coordinate variance $|(I-\Pi_X)x|_n^2$.

Induct on the finitely many queries. Empirical second moments converge to the corresponding expectations, with Gram matrices of inputs bounded below in the limit by $\epsilon^2 I$. Indeed at the limiting site the inputs use independent seeds which do not enter the site evolution, since only the independent Gaussian innovations of the responses drive it. More explicitly, use the same iid innovation vectors to build reference rows with deterministic limiting regression coefficients. The initial rows are iid. At each step empirical $L^2$ closeness to these rows passes through the bounded-input Lipschitz local flow and the features, then through inversion of the fixed-size Gram matrix, and then through the next Gaussian update. This proves the induction by the ordinary law of large numbers. The limiting response is Gaussian independent of this site's initial variables and seeds. Its covariance is the feature second moment plus $\epsilon^2 I$ by construction of the regressions. Extra queries of $g'v^y$ with separate regularization can be appended for observing the force.

**Returning action.** Stack $b(t,Z^\beta(t))$ across sites as columns of $D$ at the observation times. Conditional on all forward answers,
$$
 A^T D=X(X^TX)^{-1}H^TD+(I-\Pi_X)A_0^TD .
$$
The first term tends to zero in empirical rms. Indeed $H^TD/n\to0$, because conditional on all limiting Gaussian inputs and the initial difference, either tag still has uniform planar marginal and $b$ has mean zero. In the second term removing the finite-rank projection costs $O(1/n)$ in expected squared empirical norm at fixed mesh, by the boundedness of $D$ and independence of $A_0$. The remaining rows are independent Gaussian conditional on the past with covariance $D^TD/n$ tending to the deterministic one in Section 5. Coupling by the continuous matrix square root proves joint empirical convergence to $J$ independent of the forward process. Independence of $A^T$ and $A$ would have been an invalid shortcut.

**Removing regularizations.** With probability tending to one the restored matrix has operator norm at most a fixed constant (apply a $1/4$-net in both unit spheres and a scalar Gaussian tail), and its maximum diagonal tends to zero. On these events the clipped vector field is Lipschitz in $|\cdot|_n$ with constant $C(1+M)$. Perturbing the diagonal costs $o(1)$ in that norm on bounded features. At fixed $M$, freezing the clipped input on steps of length at most $\Delta$ costs $O_T(\Delta)$ in integrated norm before propagation, because $|\dot Y_i|$ is bounded. The added column noises cost $O_T(\epsilon)$ in expected integrated norm on these events.

For the comparison to the exact flow, at each time and conditional on $A$ and the initial shift between tags, each true planar array separately is uniform on the full torus by volume preservation. Thus each true $h_i$ has a uniform Gaussian tail after averaging over the matrix, since at uniform positions its conditional variance given positions is at most one. The rms clipping error is at most $C\exp(-cM^2)$. Gronwall therefore bounds the limsup expected trajectory error on the good events by
$$
 C_T e^{C_T(1+M)}(\Delta+\epsilon+e^{-cM^2}).
$$
Here the initial spherical replacement and diagonal errors vanish first. Take $n\to\infty$, then $\Delta,\epsilon\to0$, then $M\to\infty$. On the limiting site the grid law tends to (3) by Section 6. In detail, couple the Gaussian responses to the continuum inputs by their joint feature moments, adding independent noise of variance $\epsilon^2$ at the grid points. This coupling can be constructed successively by the regression formula with the continuum features included in the Gaussian family. At each step the new features use only earlier grid inputs. The error of the held driver is bounded in $L^2$ by the earlier trajectory error plus $C\Delta+\epsilon$ and the Gaussian clipping tail. The integrated comparison of Section 6 and Gronwall give the assertion.

At fixed observation times, the matrix and its transpose act continuously in empirical rms on the bounded Lipschitz features on the good events. Products with local smooth factors can first be tested with bounded truncations of the outputs. For the true paths, each of $A g$, $A(g'v^y)$ and $A^T b$ has uniformly bounded fourth moments by the same one-tag uniformity argument. The limiting site has the same moment bounds. Truncation can therefore be removed for all asserted Gram statistics by uniform integrability, including on the discarded events. Displacements satisfy these bounds by integration. This finishes the vanishing-error argument.

## 8. Arbitrarily many active scales, with zero forcing work in every band

The following version strengthens the physical test of the construction. Fix any integer $J\ge0$ independently of dimension. In Section 2 replace the initial stream function by
$$
 \psi^{(J)}(x,y)=\sum_{j=0}^{J} L_j^{-4/3}\psi(L_j x,L_j y),\qquad L_j=4^j .
$$
Use the **single** planar Euler solution from this total initial field. In the rms formula replace $25/8$ by $(25/8)\sum_j L_j^{-2/3}$. The formula for $b(0)$ in Section 3 gives its lowest horizontal-frequency part. Higher horizontal frequencies are orthogonal to it. The proof of convergence only used smooth bounds on the fixed planar solution and its horizontal mean condition on $v^y$, so it applies verbatim for each $J$. Equation (2) is unchanged. Energies in the initial planar groups decay as $L_j^{-2/3}$ and the total initial variance is bounded independently of $J$.

For any radial Fourier projector $\Pi$, at **every** time
$$
                       \langle\Pi u,\Pi f\rangle=0 .                     \tag{6}
$$
Indeed the horizontal average of $v^y$ is zero by divergence and zero spatial mean. Every term in $W_i$ involves two distinct cells with nonzero horizontal frequency in at least one cell. The same is true of the mixed pressure gradient. In contrast the planar velocity uses only single-cell modes and two-cell modes with no horizontal frequency at all. The other components have zero force. This proves (6) by support, also for fixed $A$. The force is dynamically important even though its work vanishes shell by shell.

Define positive flux through a cut $R$ to be the nonlinear input to modes with $|k|>R$, using kinetic energy $|u|^2/2$ and dividing by $n$. Pressure does no band work either. For every cut
$$
                         2 L_j<R<\sqrt5 L_j
$$
the flux at zero time is **exactly $3/4$**. In fact triples of initial planar frequencies summing to zero must be in a single scale group. If only one group member is at the largest scale, in one of its nonzero coordinates the two smaller modes combined are at most half as large. If two are at the largest scale their sum is either zero or has length at least that scale, exceeding any smaller frequency. Within each group the energy derivative of the highest mode is $3/4$ by Section 4 and the factor $L_j(L_j^{-1/3})^3=1$. The total derivative in an entire group is zero by planar energy conservation applied to its own modes. The fixed shear is orthogonal to the planar core and has constant band energy. The transported component starts entirely below each cut.

In particular for the finite list $R_j=2.1 L_j$ there exists $t_J>0$, independent of $n$ and $A$, such that the time-integrated flux across **each** cut is at least $3t/8$ for $0<t\le t_J$. Indeed this lower bound holds for the planar part alone by smoothness and continuity at zero. The transported energy above each cut starts at zero and stays nonnegative. The normalization per spatial coordinate multiplies these fluxes by $n/d\to1/3$. This establishes simultaneous forward transfer across an arbitrarily long finite list of separated scales. It does not assert locality of the interactions across groups, a bound on $t_J$ uniform in $J$, or persistence in a stationary cascade.

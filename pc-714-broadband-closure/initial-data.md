# A short-time prediction theorem on the whole space from initial data alone

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Working paper for [PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). Written with OpenAI Codex. Proposed mathematical result, subject to external review.

## 1. Class and result

Use velocity and length units $U,L$ so that in dimensionless units the initial divergence-free velocity $a$ on $\mathbb R^3$ satisfies, in every realization,
$$
 \max\{\|a\|_\infty,\|\nabla a\|_\infty,[\nabla a]_{1/2}\}\le1.             \tag{1}
$$
Use Euclidean and ordered tensor Frobenius norms. The last seminorm is the supremum of the Frobenius norm of the gradient difference divided by the square root of distance. Physical bounds for the three quantities are $U,U/L,U/L^{3/2}$. No spatial decay, periodicity, Fourier cutoff, analyticity or small high-mode energy fraction is required. Assume a translation-invariant initial probability law. Isotropy is optional.

Evolve by the unforced projected mild incompressible Navier–Stokes equation with $0<\nu\le1$ in these units and put $T_0=1/512$. Here $\nu=\nu_{\rm phys}/(UL)$. Fixing the projected equation fixes the pressure gradient convention for nondecaying flows. Use its bounded mild evolution. No choice between different rough weak solutions is made. The time interval is short in units of $L/U$.

**Theorem D.** The following approximations for $0\le t\le T_0$ use initial joint velocity moments through order
$$
 3D_n,\qquad D_n=3n^3(2n^4+1)^3,\qquad n=1,2,\ldots .
$$
The coefficients depend on the viscosity, time and an initial class bound. The moment order and absolute error bounds are uniform over this entire range of viscosities and initial laws. Write $e_n=127\,n^{-3/2}$.

* The entire two-point velocity tensor, including unequal times, has a prediction with uniform Frobenius error at most $4e_n$. A centered covariance costs at most $8e_n$. The same estimates apply to one-point second moments and Reynolds stresses.
* The kinetic energy spectral **measure**, including its pushforward to radial frequencies, has error at most $2e_n$ in total variation norm.
* The instantaneous nonlinear spectral input, as a signed measure, has error at most $24e_n$ in total variation norm. A time integral costs at most another factor of the integration length. This controls arbitrary bands and cumulative fluxes, including when a density does not exist.

The input for full spectral measures consists of the moment **functions**, at arbitrary relative positions, up to this order. A specified two-point prediction to any positive tolerance uses finitely many initial moment values with sufficiently accurate arithmetic. So do specified smooth frequency tests with effective integrable kernels, as described below. The bound for sharp bands is an information bound with the entire moment functions available. There is no general finite-query inversion of a discontinuous spectral test asserted here.

This gives an algebraic error bound of order $D^{-1/10}$ in available moment order for all three targets. It has a high cost, and is not an estimate on the number of operations or the conditioning of moment inversion. The proof has two ingredients. First prove uniform local flow control and quantitative dependence on data anywhere in space. Then apply a positive polynomial approximation to a map from local samples of the initial field to a patch of the evolved field. All predictions are expectations of polynomials. The procedure needs neither an adjustable decay rate nor a supplied bound on the future solution.

## 2. A priori bounds and the pressure convention

Let $G_s$ be the whole-space heat kernel at heat time $s$. Denote the instantaneous class norm in (1) by $A$. Set $F=u\otimes u$, $H=\sum_{i,j}\partial_i u_j\,\partial_j u_i=\partial_i\partial_j F_{ij}$ with summation. Use
$$
 \nabla p=\int_0^1 \nabla G_s*H\,ds+
             \int_1^\infty \nabla\partial_i\partial_j G_s*F_{ij}\,ds.     \tag{2}
$$
The differentiated far integral is absolutely convergent. Since $-\Delta p=H$, the projected nonlinearity is $-\operatorname{div}F-\nabla p$. In particular there is no added spatially constant acceleration. Convolution of (2) with $G_\sigma$ gives the integral of the three-derivative kernel from $\sigma$ to infinity against $F$. This proves compatibility with the projected mild formulation.

For $j=1,\ldots,5$ let $(c_1,\ldots,c_5)=(2,2,3,5,9)$. Direct Gaussian differentiation gives
$$
 \|\nabla^jG_s\|_1\le c_j s^{-j/2},\qquad
 \||x|^{1/2}\nabla^jG_s\|_1\le 2c_j s^{1/4-j/2}.
$$
Indeed the squared Frobenius norm of $\nabla^jG_s/G_s$ integrated against $G_s$ is $3\cdot4\cdots(j+2)/(2s)^j$. To see this use the Gaussian Hermite polynomials in each coordinate, whose squared norms are the factorials by integration by parts, and sum over the ordered derivatives. Apply Cauchy–Schwarz and $\int |x|^2G_s=6s$.

We have $\|H\|_\infty\le A^2$ and $[H]_{1/2}\le2A^2$. Consequently
$$
 \|\nabla p\|_\infty\le10 A^2,\qquad
 \|\nabla^2p\|_\infty\le37 A^2,\qquad
 [\nabla^2p]_{1/2}\le118 A^2.                                            \tag{3}
$$
For the gradient integrate the first and third derivative bounds. For the Hessian use cancellation of the local second derivative against $H(x)$, giving $4c_2\int_0^1 s^{-3/4}ds=32$ plus $c_4=5$ for large times. For a displacement of length $r\le1$ split the local integral at $r^2$. The two endpoint bounds give $64r^{1/2}$ on the lower part. The third derivative acting on $H$ after cancellation gives $4c_3r\int_{r^2}^1 s^{-5/4}ds\le48r^{1/2}$ on the upper part. The far part contributes at most $(2/3)c_5r$. For larger displacements use twice the supremum. Constants here multiply $A^2$.

For smooth starts the matrix $\nabla u$ satisfies an advective heat equation with source $-(\nabla u)^2-\nabla^2p$ in the matrix convention $(\nabla u)_{ij}=\partial_j u_i$. Its supremum and half-Hölder source bounds are $38A^2$ and $120A^2$. As long as $A\le2$ the velocity and gradient are bounded by $1+40t$ and $1+152t$. The gradient seminorm is at most $e^t(1+480t)$. Indeed start two backward diffusions at their terminal positions using drift $-u(t-s,\cdot)$ and the same Brownian increment of size $\sqrt{2\nu}$. Their separation is at most $e^{2s}$ times the original separation. Apply the transport-diffusion representation to the difference and take the half power. The representation follows by Itô's formula, with the source integrated from zero to $t$. Each bound is strictly below 2 through $T_0$.

Here are details justifying continuation. The kernel taking $F$ into the heat-regularized projected divergence has $L^1$ operator norm at most $12/\sqrt{\nu t}$. This follows by summing the first derivative acting on the tensor (even $\sqrt3 c_1$ suffices) and the integral of the third derivative from $\nu t$ to infinity. The quadratic mild equation therefore has a contraction on a short interval in bounded uniformly continuous fields, restarting with length depending only on the velocity bound and $\nu$. Spatial derivatives commute with the kernel. For smooth bounded starts persistence of each derivative follows inductively on smaller such intervals by absorbing the terms with the highest derivative and bounding the others by the lower derivative estimates. This justifies the bootstrap and rules out premature breakdown. For (1) use spatially mollified starts, which preserve the norm bounds. The contraction gives convergence in uniform velocity on successive intervals for each $\nu>0$. The uniform derivative and Hölder estimates give convergence of gradients by difference quotients and pass (3) to the limit. Thus $A\le2$ throughout and the bounded mild solution is unique. No uniformity of the contraction step as $\nu\to0$ is needed.

## 3. Weighted stability on an unbounded domain

Use $\rho=(1+|x|^2)^{-2}$ and $\|f\|_\rho^2=\int\rho |f|^2$. We claim that for any two flows in §2,
$$
 \|u(t)-v(t)\|_\rho\le 4\|a-b\|_\rho .                                  \tag{4}
$$
The estimate holds about any center. Write $w=u-v$. In the local part of (2),
$$
 H(u)-H(v)=\operatorname{div}[(w\cdot\nabla)(u+v)].
$$
The vector inside the divergence has weighted norm at most $4\|w\|_\rho$. The operator $S=\int_0^1\nabla\operatorname{div}G_s\,ds$ has unweighted $L^2$ norm at most one by its Fourier multiplier. Conjugate by $m=\sqrt\rho$. The commutator kernel is bounded using
$$
 |m(x)/m(y)-1|\le |x-y|+|x-y|^2 .
$$
Its $L^1$ majorant has integral at most $c_2(2\sqrt6+\sqrt{60})$ by the Gaussian second and fourth moments. Thus the weighted operator norm is less than 27. One can first integrate from $\epsilon>0$ and pass to the limit by the multiplier convergence and absolute commutator estimate. This also justifies the bound for spatially nondecaying fields.

For the far pressure use $K(x)=\int_1^\infty|\nabla^3G_s(x)|\,ds$. Then $\|K\|_1\le6$ and $K\le10\rho$. For $r=|x|\ge1$ bound the tensor by $(r^3/(8s^3)+3\sqrt3\,r/(4s^2))G_s$ and integrate from zero to infinity to get $(30+18\sqrt3)/(8\pi r^4)<2.5/r^4$. For $r\le1$ use the same integrand on $s\ge1$ directly. Since $\int\rho=\pi^2$ and $\rho*\rho\le32\pi^2\rho$ by splitting according to which radius exceeds $r/2$, Cauchy–Schwarz under the convolution gives an operator norm at most $\sqrt{6\cdot320\pi^2}<139$. Multiply by $\|u\otimes u-v\otimes v\|_\rho\le4\|w\|_\rho$.

Test the difference equation with $\rho w$. The pressure contribution is bounded by $4(27+139)\|w\|_\rho^2$. The transport and velocity-gradient terms each cost at most $2\|w\|_\rho^2$ since $|\nabla\rho|\le2\rho$. Diffusion costs at most $\nu\|w\|_\rho^2$ by completing the square. Thus $\frac12\partial_t\|w\|_\rho^2\le669\|w\|_\rho^2$, proving (4) because $\exp(669/512)<4$. Smooth approximation and spatial cutoffs justify the integrations by parts. In particular the estimates are insensitive to periodic box size and require no chosen decay of the initial field at infinity.


## 4. Replacing the dynamics by polynomials in local initial values

Let $\mathcal A$ be all deterministic starts satisfying (1), with zero divergence. It is compact in the weighted metric by local Arzelà–Ascoli and the integrable tail of $\rho$. It is closed under translations. Write $U_t(a)$ for the unique evolution. On $J=[-1/2,1/2]^3$ its $L^2(J)$ Lipschitz constant in the weighted metric is at most $7$ by (4), because $\rho^{-1/2}\le7/4$ there.

On the cube $[-n^3,n^3]^3$ take a uniform mesh of step $1/n$. Independently replace each scalar nodal value $z$ by
$$
 Y=2\,{\rm Binomial}(n^3,(1+z)/2)/n^3-1 .
$$
The probability of a label array $y$ is a polynomial $P_y(a)$ in the initial samples of total degree at most $D_n$. This randomization is a device for computing polynomial coefficients. The final predictor sums over the labels. It entails no assumption of independence among the physical initial velocities. Let $a_y$ be the trilinear interpolant, zero outside the cube.

The mean squared weighted distance to $a$ is at most $81 n^{-3}$. Indeed the deterministic interpolation error at each point inside is bounded by $(2/3)(\sqrt3/n)^{3/2}$ from Taylor's formula, since the convex weights reproduce affine functions. The variance of the interpolant is at most $3/n^3$ by Jensen. Outside, the squared error in the weighted norm is at most $4\pi n^{-3}$. Thus the constant is bounded by $(4\cdot 3^{3/2}/9+3)\pi^2+4\pi<81$.

For each label choose a vector patch $V_y(t,z)$ on $[0,T_0]\times J$ of supremum norm at most two, so that for all $a\in\mathcal A$ and all $t$,
$$
 \|V_y(t)-U_t(a)\|_{L^2(J)}
 < 14\|a-a_y\|_\rho+n^{-3/2}.                                          \tag{5}
$$
For existence take a nearest admissible start to $a_y$, apply the evolution to that start and restrict it to $J$. The triangle inequality and the constant 7 give the bound even without the slack. The next section explains how to find computable patches without an oracle for a nearest incompressible start.

For $H_n(a,t,z)=\sum_yP_y(a)V_y(t,z)$, averaging (5) gives
$$
 \sup_{a,t}\|H_n(a,t,\cdot)-U_t(a)\|_{L^2(J)}\le127 n^{-3/2}=e_n.
$$
The use of patches avoids a derivative loss in pointwise evaluation. Write $(\tau_xa)(z)=a(x+z)$. Set
$$
 p_n(a,t,x)=\int_J H_n(\tau_{x-z}a,t,z)\,dz .
$$
This is a translation-equivariant polynomial functional, of degree at most $D_n$, with $|p_n|\le2$. By Jensen, stationarity under spatial translations of **the initial law** and translation equivariance of the dynamics,
$$
 \mathbb E|p_n(a,t,x)-U_t(a)(x)|^2
 \le \mathbb E\int_J|H_n(a,t,z)-U_t(a)(z)|^2\,dz\le e_n^2.              \tag{6}
$$
Here only the spatial translations are stationary. The flow may be freely decaying. The estimate is uniform in $x$ and $t$. Bounded continuous polynomial patches may be replaced by rational piecewise multilinear patches as below.

## 5. A terminating construction at each positive viscosity

The following details distinguish existence of a polynomial on a compact class from a way to select its coefficients. We allow arbitrary finite cost. Take computable $0<\nu\le1$, a positive integer $n$, and standard computable real arithmetic. It suffices to find a patch passing the strict test (5) uniformly. Rational continuous piecewise multilinear patches with nodal Euclidean norms strictly below two form a dense family among continuous patches of bound two, by a tiny contraction toward zero before interpolation. A patch with uniform positive margin exists by §4. Dovetail their tests. The following is a semidecision procedure for a strict uniform margin.

1. Encode the field and its first derivative on a dense rational lattice (the union of expanding dyadic grids), with bounded entries. Retain the unit bounds, trace zero, Lipschitz bound on the velocity, half-Hölder bound on derivatives and the Taylor remainder bound $(2/3)|x-y|^{3/2}$ at every pair. These are closed constraints. The extensions are exactly the compatible $C^{1,1/2}$ jets in (1), since the remainder forces differentiability. In the product of bounded coordinate boxes a violation is detected by finite precision on finitely many coordinates. The same holds for the time constraint $0\le t\le T_0$. The product with the time interval is effectively compact: one can recognize a finite open cylinder cover by checking a finite-dimensional rational box cover after restricting to the finitely many coordinates used. A strict open cover is eventually certified by subdivision.
2. The weighted distance to $a_y$ can be approximated uniformly from finitely many grid values. Bound both tails by the explicitly integrable weight, split at the cube boundary and use the spatial Lipschitz constant for the input and the given interpolant on each cell. Take square roots with absolute error control.
3. To enclose $U_t(a)$ uniformly on $J$, use a clipped mild equation for this coefficient search only. Replace $u\otimes u$ by $\pi_2(u)\otimes\pi_2(u)$, where $\pi_2$ is Euclidean projection onto the closed radius-two ball. The product is bounded by four and has Lipschitz constant four. The weighted spacetime supremum norm with factor $e^{-\lambda t}$ gives contraction constant at most $48\sqrt{\pi/(\lambda\nu)}$ by §2. Pick a rational $\lambda$ making this less than $1/2$. Iterating from zero gives an explicit uniform tail by the geometric series times $e^{\lambda T_0}$. The limit agrees with $U$ by the bootstrap. This potentially enormous computation is part of the coefficient selection. Its iteration count is unrelated to $D_n$.
4. Each finite iterate is uniformly computable on compact spacetime sets from finitely many rational nodal enclosures at any prescribed positive tolerance. For the heat term one can integrate against a fixed Gaussian shifted by $\sqrt{\nu t}$ times the integration variable, using the uniform Lipschitz bound also at $t=0$. In each nonlinear integral drop the last interval of length $\eta$ with error at most $96\sqrt{\eta/\nu}$. On the remainder the kernel is a first Gaussian derivative plus an integral of third derivatives starting at heat time at least $\nu\eta$. Truncating that heat integral at $S$ costs at most $6/\sqrt S$ in kernel $L^1$. With heat times now in a positive compact interval truncate spatial integrals by Gaussian tails, then apply finite quadrature recursively. A uniform spatial modulus at each finite iterate follows from the initial Lipschitz modulus by convolution with the same integrable kernel majorant and the factor four. For the time modulus, write the nonlinear integral in the lag variable, use the previous iterate's time modulus on the common lags and bound the remaining interval of length $h$ by $96\sqrt{h/\nu}$. This supplies the uniform approximations on $J$ needed to test (5).
5. Consequently for each candidate patch the strict success regions admit enumerable open cylinder enclosures covering every admissible pair where the inequality holds strictly. More explicitly, at precision $2^{-k}$ use the preceding finite quadratures, with the uniform error bounds valid on admissible jets, to enumerate small open boxes of finite coordinates on which the resulting upper error bound is strictly below the lower estimate of the right side. Include all cylinders detecting any violated jet constraint. If the patch has a uniform positive margin the union covers the entire ambient compact product. An exhaustive search finds a finite subcover. A passing patch satisfies (5) on all admissible inputs. There are finitely many labels at each $n$.

This construction quantifies required moment order uniformly. Neither the arithmetic complexity nor the accuracy needed for entries of the input moments is claimed to be uniform as viscosity decreases. Every spatial patch integration in a fixed two-point prediction can be approximated with a certified mesh from the known polynomial coefficients, the initial Lipschitz bound and bounded inputs. Only finitely many queries are then needed, including repeated positions for polynomial powers.

## 6. Passing to spectral energy and nonlinear transfer

For an equivariant stationary random field write $\|X\|=(\mathbb E|X(0)|^2)^{1/2}$. The unitary spatial translations on the initial probability space admit a joint spectral resolution $\Pi$. One can work in the closed translation span of the bounded, mean-square continuous observables in use. With $X,Y$ vector-valued, put $\mu_{X,Y}(A)=\sum_i\langle X_i,\Pi(A)Y_i\rangle$ on the complexification. Its Fourier transform with the corresponding translation sign is the spatial two-point pairing. Orthogonality on disjoint sets and Cauchy–Schwarz imply
$$
 \|\mu_{X,Y}\|_{\rm TV}\le\|X\|\|Y\|
$$
for the full variation norm, by summing over arbitrary finite partitions. Taking real parts or pushing forward under $k\mapsto |k|$ cannot increase this bound. Set $u=U_t(a)$ and $p=p_n(a,t,\cdot)$.

The energy measure is $\frac12\mu_{u,u}$. Use $\frac12\mu_{p,p}$. The error is at most $2e_n$ by (6). For the full tensor covariance at two positions or times use the corresponding expected outer product of approximations. The Frobenius difference is bounded by $4e_n$, and subtracting mean products costs at most another $4e_n$.

For transfer use
$$
 N=-\operatorname{div}(u\otimes u)=-(u\cdot\nabla)u,\qquad
 \mathcal T=\operatorname{Re}\mu_{u,N}.
$$
The pressure contributes zero to the scalar cross-measure because $u$ is divergence free and pressure gradients are longitudinal at nonzero frequencies. The mean gradient is zero by (2) and stationarity. This gives the nonlinear spectral energy input with the viscous term excluded. The same formula follows by first using smooth frequency tests and the filtered energy balance. The velocity, its gradient and $N$ have respective norms at most $2,2,4$. The total mass of $\mathcal T$ is zero by incompressibility and homogeneity.

For $K=1/e_n$ use the approximate measure
$$
 -\,\operatorname{Re}\mu_{p,\operatorname{div}(p\otimes p)}\big|_{|k|\le K}.
$$
Define the derivative here by the bounded multiplier $ik_j$ on the retained ball. It only needs cross-measures of $p_i$ with $p_i p_j$, hence moment order at most $3D_n$. No exact solenoidality of $p$ is required. Outside the ball, $\|u_{>K}\|\le2/K$, so the missing variation is at most $8e_n$. Inside it, replacing the first velocity by $p$ costs at most $4e_n$. Finally transfer the derivative onto the first argument on each spectral set. Cauchy–Schwarz in the component and derivative indices gives the last cost at most
$$
 \|\nabla p_{\le K}\|\,\|u\otimes u-p\otimes p\|
 \le (2+Ke_n)4e_n=12e_n .
$$
This yields the claimed $24e_n$. The construction also works with a prescribed smooth test of compact frequency support by taking $K$ larger than that support or dropping the cutoff on the tested interval once $1/e_n$ exceeds it. Its inverse Fourier kernel and the inverse kernels for differentiated tests allow controlled spatial truncation and quadrature. For tests already supported inside a fixed radius $R$ the direct bound is $(4+4(2+Re_n))e_n$ times the supremum norm of the test.

For example at $n=1024$ the transfer error bound is below $0.094$ in the stated units but the sufficient moment order is above $10^{47}$. This is an upper bound on sufficient information. No comparable lower bound on computational cost follows. The statement controls the spectrum as a measure. It gives no uniform pointwise error for a spectral density. Neither time stationarity, an inertial interval nor persistence beyond the indicated time is concluded. The argument is independent of any singular solution or nonuniqueness conjecture.



## 7. A continuation test using only the initial class

There is also a one-sided test for a longer computable time $T$ at fixed computable $0<\nu\le1$. It applies to (1) or a specified translation-invariant subclass with additional effectively closed initial constraints in the jet representation. For example one may impose improved derivative bounds via inequalities on rational grids. Require a nonempty class. No bound on the unknown evolution is entered.

For integers $M\ge2$ in parallel, run the clipped integral equation of §5 with radius $M$ in place of two. Take $\lambda>0$ rational large enough that $24M\sqrt{\pi/(\lambda\nu)}<1/2$. Test
$$
 \sup_{a,t\in[0,T]} |u^{[M]}_a(t,0)|<M ,
$$
where the supremum runs over admissible starts and times. The finite-cover argument in §5 semidecides this strict inequality. Translation invariance extends it to all positions. Passing certifies the true mild solutions by coincidence of the clipped and original equations. Conversely, if all these starts have bounded mild solutions on this interval with a common finite supremum bound, every integer larger than that bound works by uniqueness of the clipped equation. The test therefore terminates exactly in this uniform boundedness regime. A nonterminating search is not evidence of a singularity.

After success, the Lipschitz dependence of the clipped fixed point on the initial condition in supremum norm gives
$\sup_t\|u_a(t,\cdot+y)-u_a(t)\|_\infty\le2e^{\lambda T}|y|$.
This follows by comparing a translate to the original solution. The Frobenius gradient is bounded by $G=4e^{\lambda T}$ since the operator norm bound implies a Frobenius bound at most $\sqrt3$ times as large. One may use smoothness for positive time or spatial difference quotients. For a direct justification of gradient persistence, apply the projected heat contraction on short intervals to the solution and its spatial derivatives with smooth approximations of the start. The strict margin makes the clipping inactive on the converging approximations.

The calculation in §3 now gives
$$
 \|u_a(t)-u_b(t)\|_\rho
 \le H\|a-b\|_\rho,\qquad H=\exp((55G+279M+1)T).
$$
Replace 14 in (5) by $(7/2)H$, the patch bound by $M$, and $e_n$ by $e'_n=(1+63H/2)n^{-3/2}$. The same moment orders work. Errors for the tensor and energy measure are at most $2M e'_n$ and $M e'_n$. With cutoff $1/e'_n$, the instantaneous transfer error is at most
$$
 [MG^2+MG+2M(G+1)]e'_n .
$$
The three terms bound the omitted spectrum, the first velocity replacement and the differentiated product replacement. The constants after this test can be very large and depend strongly on $\nu$. Only the initial short-time theorem has the uniform constants of §1. The test neither assumes nor proves global regularity.


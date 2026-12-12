# A direct third-order forecast with sharp small-time exponents

Denis Titov (DTitovAI), independent researcher · 12 December 2026  
Companion to [the whole-space theorem](initial-data.md). Developed with OpenAI Codex. Written result for review.

## Theorem F

Use the dimensionless initial class, projected pressure convention and time interval of Theorem D. For the uniform relative bounds on the **entire spectrum** add $\|\nabla a\|\le(5/4)V$ in the ensemble root-mean-square norm defined below. This scale condition is checkable from the initial two-point tensor. It is unnecessary for bounds restricted to $|k|\le1$. Let $V^2=\mathbb E|a(0)|^2$, $E_0=V^2/2>0$. Denote the energy measure by $E(t)$ and the signed instantaneous nonlinear input measure by $J(t)$, with the same normalization as in Theorem D. Put $I(t)=\int_0^t J(s)\,ds$. Norms of measures below are full total variation. Absolute errors divided by $E_0$ are fractions of initial energy. They are not relative to the possibly small net transfer.

Let $H(t)=G_{\nu t}*a$. Form the **initial-data prediction**
$$
 J^{[3]}(s)=\operatorname{Re}\mu_{H(s),-\operatorname{div}(H(s)\otimes H(s))},\qquad
 I^{[3]}(t)=\int_0^t J^{[3]}(s)\,ds ,
$$
$$
 E^{[3]}(t,dk)=e^{-2\nu t |k|^2}E(0,dk)+
   \int_0^t e^{-2\nu(t-s)|k|^2}J^{[3]}(s,dk)\,ds .                      \tag{9}
$$
These are linear operations on the initial two- and three-point **moment functions**, using spatial heat convolution in each argument before multiplying at a common observation position. The predicted energy is allowed to be a signed approximation. For nonnegative scalar energy one may take its positive part, which cannot increase variation error against a positive target.

For $0<t\le1/512$, $0<\nu\le1$,
$$
 \frac{\|J(t)-J^{[3]}(t)\|_{\rm TV}}{E_0}\le10.14\,t,\qquad
 \frac{\max\{\|I(t)-I^{[3]}(t)\|_{\rm TV},\|E(t)-E^{[3]}(t)\|_{\rm TV}\}}{E_0}
 \le5.07\,t^2 .                                                       \tag{10}
$$
The two-point correlation tensor at any separation has a third-order approximation of Frobenius error at most $5.07\,V^2t^2$ at equal times. The same bound holds for the centered tensor by subtracting the unchanged mean product.

More precisely, for either target $Y=I$ or $E$ let $r_j(Y,t)$ be the infimum over prediction rules using all initial joint velocity moments of orders at most $j$ of the supremum of $\|\widehat Y-Y(t)\|_{\rm TV}/E_0$ over this class with $E_0>0$. Include viscosity and time as known. The following bounds also hold on restricting to isotropic laws and radial spectra:
$$
 0.12\,t\le r_2(Y,t)\le2.6\,t,\qquad
 0.04\,t^2\le r_3(Y,t)\le5.07\,t^2 .                                  \tag{11}
$$
The $r_2$ lower bound persists with the complete single-point velocity distribution added. This extra information is not assumed in the $r_3$ lower bound. The power laws, not the prefactors, are sharp. At $t=1/512$ the second-order lower bound is $0.0234375$ percentage points and the third-order upper bound is below $0.001935$ percentage points. This gives a factor exceeding **12.1** between the two worst-case risks. The comparison also holds for the scalar energy and cumulative nonlinear input of the unit sphere alone, since that set witnesses both lower bounds. A scalar supremum over all measurable radial bands also works. The last section extends (11) to mixing laws with finite-range dependence at the start, for the full measures and for a fixed band of positive width.

## Proof of the direct rule

For a translation-equivariant field $v$ write $\|v\|^2=\mathbb E|v(0)|^2$. All transformations below take place on the original probability space. By §2 of Theorem D,
$$
 \|u(t)\|_\infty\le1+40t\le1.08,\qquad
 \|\nabla u(t)\|_\infty\le1+152t\le1.3 .
$$
The norms on the right are uniform pointwise bounds over space and samples. Homogeneity gives $\|u(t)\|\le V$. Indeed the projection onto transverse vectors in the translation spectral representation is self-adjoint, fixes the incompressible velocity and annihilates the pressure contribution. At frequency zero the gradient vanishes in that representation, since convolution with the differentiated kernels of the pressure formula kills the invariant component. The advection term pairs to zero by translation invariance of the mean divergence of $u|u|^2/2$. Heat contributes $-\nu\|\nabla u\|^2$ to the energy derivative. These identities can first be tested on positive times and integrated to zero using strong continuity. Equivalently one can truncate frequencies in the integrated energy balance and use the uniform gradient bounds to remove the truncation.

Put $N(v)=-\operatorname{div}(v\otimes v)$. Then $\|N(u)\|\le1.3V$. The projected heat equation and contraction in the translation Hilbert norm imply
$$
 \|u(s)-H(s)\|\le 1.3 V s,\quad
 \|\nabla H(s)\|\le\|\nabla a\|,\quad
 \|u\otimes u-H\otimes H\|\le2.08\|u-H\| .
$$
For the transfer difference, replacing the first argument by $H$ costs at most $1.3V\|u-H\|$. In the second replacement transfer the frequency derivative onto $H$ when estimating the variation, giving the bound $\|\nabla H\|\|u\otimes u-H\otimes H\|$. This gives
$$
 \|J-J^{[3]}\|_{\rm TV}\le (1.3V+2.08\|\nabla a\|)1.3 V s .
$$


On a ball $|k|\le R$ the same argument replaces $\|\nabla a\|$ by $\min(\|\nabla a\|,RV)$. Under the full-spectrum condition the coefficient is at most $(1.3+2.08\cdot1.25)1.3=5.07$ times $V^2$. Integrate in time. For energy use the true balance in (9) with $J$ in place of $J^{[3]}$, obtained first on bounded spectral sets using the equation and then by exhaustion. The heat multiplier contracts variation. Dividing by $E_0$ gives (10). For $R=1$ use $4.394$ in place of $5.07$ and twice that in place of $10.14$ without the gradient-to-velocity condition.

For correlations use the velocity matrix spectral measure, replacing its nonlinear term by both cross terms of $H$ with the **projected** $N(H)$. Integrate with the same heat factor as (9). The variation estimate for the matrix cross terms in Frobenius norm is unchanged per term. Indeed for each spectral set, sum the squared component pairings and use Cauchy–Schwarz. For a differentiated tensor use the frequency representation with a scalar control measure dominating the component spectra. The pointwise matrix cross density is a Gram block, so contracting either vector by a matrix of norm one cannot increase the bound by the product of its two diagonal block square-root traces. A divergence costs $|k|$ and the transverse projection has norm one. Assign $|k|$ to the first argument before spectral Cauchy–Schwarz. Thus the two terms together cost at most $2(5.07)V^2s$. Fourier transformation of the integrated measure gives the uniform correlation estimate. The spatial mean is unchanged because projected advection is a divergence. The covariance-only upper bounds use $J^{[2]}=0$, $E^{[2]}=E_H$ and $\|J(s)\|_{\rm TV}\le1.3V^2$.

## The second-order lower example

Use a periodic solution extended to the whole space with uniform random translation and independent Haar orthogonal transformation of argument and velocity. With $\lambda=1/4$ use signs $\sigma=\pm1$ in
$$
 a_\sigma=\lambda(\cos z,\ \cos x-2\sigma\sin x\cos z,\ 0) .
$$
The Fourier tensors match since the changed modes are disjoint from the other modes. Uniform $x\mapsto-x$ in the initial sample shows equality even of the local velocity law. The unscaled supremum and gradient are at most $\sqrt6$ in the stated norms: bound $(\sin x+2\sigma\cos x\cos z)^2$ by $1+4\cos^2z$. For the Hessian sum the squares of the two pure derivatives and twice the mixed term in the second component together with the first component's derivative. The result is at most $1+(1+4\cos^2z)+4\cos^2z+8\sin^2z=10$. The gradient half-Hölder bound before scaling is at most $\sqrt{2\sqrt6\sqrt{10}}<4$ by interpolation of the Lipschitz and supremum bounds. Also $V^2=2\lambda^2$ and $\|\nabla a\|^2=3\lambda^2$, so both laws belong to the class even with the scale condition.

On the unit shell the half difference in kinetic energy divided by $E_0=\lambda^2$ is $e^{-2\nu t}H(\lambda,t)K(\lambda,t)$ using the vertical means of [Theorem E, §2](fixed-order.md). Here $H(\lambda,t)$ denotes the scalar return coefficient, distinct from the heat velocity above. On putting $x=\lambda t\le1/2048$, the walk bounds of [Theorem C](moments.md), now with $\mu=1/512$, give
$$
 H(\lambda,t)>0.999,\qquad K(\lambda,t)>0.497x,\qquad
 e^{-2\nu t}\ge 1-2/512.
$$
The half difference is therefore above $0.12t$. For the cumulative nonlinear input one adds $2\nu$ times the integral of the shell energy difference with the same sign. This gives both second-order lower bounds by indistinguishability.

## The third-order lower example

Use the same randomizations on the following two laws. Set $\lambda=1/\sqrt6$. The first starts from $\lambda(\sin z,\sin x,\sin y)$ and the second from a uniform cyclic permutation of the single shear $\lambda(\sqrt3\sin z,0,0)$, moving coordinates and vector components together. They have identical two-point tensors. Translation by $(\pi,\pi,\pi)$ reverses the entire initial field, so every odd joint moment vanishes. In each case the velocity, gradient and second derivative have uniform bounds $\sqrt3\lambda$, and the half-Hölder bound of the gradient is at most $\sqrt6\lambda=1$. Here $V=1/2$ and $\|\nabla a\|=V$.

The single shear evolves by heat alone. In the interacting triple the initial $C=N(a)$ is already solenoidal and supported at radius $\sqrt2$, with three transverse sine-cosine products. Its norm is $\sqrt3\lambda^2/2=V/\sqrt{12}$. Let $P_*$ select this radius. In the full mild equation use $H(s)=e^{-\nu s}a$ to evaluate the first interaction. This gives
$$
 \|P_*u(t)-te^{-2\nu t}C\|
 \le\sqrt2\int_0^t\|u\otimes u-H\otimes H\|\,ds
 \le (\sqrt2/2)\,2.08\,(1.3)Vt^2 .
$$
The factor $\sqrt2$ is the frequency norm on the selected sphere. Consequently
$$
 \frac{\|P_*u(t)\|}{Vt}
 \ge (1-2/512)/\sqrt{12} - \frac{\sqrt2\,(2.08)(1.3)}{2\cdot512}
 >0.283.
$$
The energy here divided by $E_0$ exceeds $0.08 t^2$. This is also a lower bound on the loss of unit-shell energy relative to the shear because the total energy is at most $E_0e^{-2\nu t}$ by the periodic Poincaré inequality. The loss has the same sign at every earlier time. Thus for the cumulative input to the unit shell the viscous integral increases the gap. Divide by two for the minimax lower bound. This calculation moreover witnesses a nonzero energy difference on the sphere of radius $\sqrt2$ itself.

These examples need not be spatially mixing. We now transfer the bounds to mixing laws, replacing the zero-width sphere by a band.


## The bounds for mixing laws

**Corollary.** The same inequalities (11) hold on restriction to isotropic mixing laws with smooth finite-range dependent initial fields. Here the range is finite for each law and is not bounded in advance across the class. This holds for the full measures with the scale condition and for the measures on $|k|\le1$ or just the scalar integrals over $1/2\le|k|\le1$ without that condition. In these last two cases one can replace $5.07$ by $4.394$ in the upper bound. The lower bound for order two still permits the additional single-point velocity law.

First compress all frequencies of both periodic pairs by $\kappa=9999/10000$, replacing $a(x)$ by $a(\kappa x)$. The flow is then the original one at time $\kappa t$, position $\kappa x$ and viscosity $\kappa\nu$. The cumulative transfer scales by the same time substitution. The band selects exactly the first shell because $\sqrt2\kappa>1$ and the zero frequency is absent. The estimates above still give strict lower bounds $0.12t$ and $0.04t^2$ for the half gaps. Indeed
$$
 (1-2/512)(0.999)(0.497)\kappa/4>0.12,\qquad
 (0.283)^2\kappa^2/2>0.04 .
$$
All starts now have strict slack in (1) since the gradient seminorm gains the factor $\kappa^{3/2}$. Both pairs have strict slack in the scale condition.

Use the isolated centers of §4 of [Theorem E](fixed-order.md) at unit scale, with exclusion distance 3. Dilate the retained process by a factor $R$ tending to infinity. Each center carries an independent periodic sample of the appropriate law including phases, orientations and the random choice of shear when applicable. In coordinates relative to that center write $b$ for the sampled compressed field and $A=\operatorname{curl}(-\Delta)^{-1}b$ on its rotated periodic lattice. It has zero mean and $\operatorname{curl} A=b$. Replace the sample by the packet
$$
 \operatorname{curl}(\eta_R A)=\eta_R b+\nabla\eta_R\times A ,
$$
where a smooth radial cutoff is one up to radius $R-\sqrt R$, zero beyond $R$ and between zero and one. Its derivatives of positive order $j$ are $O_j(R^{-j/2})$ by scaling a fixed smooth transition. Sum the packets. The two ensembles being compared use the same geometry in law.

These are stationary isotropic fields with initial dependence range at most $8R$. They are mixing, also under evolution as in Theorem E. Across all marks the periodic potentials and their derivatives have common bounds because there are only finitely many modes bounded away from zero. The error in the velocity and gradient bounds in (1) from cutting off is $O(R^{-1/2})$. For the gradient seminorm use $[\eta_R]_{1/2}=O(R^{-1/4})$ by the Lipschitz and supremum bounds. Apply the product inequality to $\eta_R\nabla b$. The other differentiated products contain derivatives of the cutoff and tend to zero in supremum and Lipschitz norm. Distinct supports are separated by at least $R$, so cross-packet differences divided by square root of distance contribute $O(R^{-1/2})$. Thus (1) holds for all sufficiently large $R$.

The matching of observations is **exact for each such $R$**. Conditional on the centers, the localization is linear in the field and its periodic potential. The latter is a fixed linear Fourier multiplier of the field, expressible on these finitely many radii as a polynomial in the Laplacian followed by curl. Moment matching through the required order therefore holds jointly with the potential by differentiation. Independence between marks at different centers preserves the matching. For the second-order pair the second sign law is also the global negative of the first, by shifting the phases of both $x$ and $z$ by $\pi$ before changing the overall sign. This remains true after localization. Isotropy implies central symmetry of each local velocity distribution, hence the two local distributions coincide.

To see the limiting values, use one underlying undilated point process. Conditional on the centers and orientations, one may take each independent uniform phase relative to the spatial origin instead of the packet center without changing the law. Use these absolute phases for the coupling at all $R$. With probability $p>0$ the origin lies inside one of the undilated unit balls. The boundary event has probability zero by the intensity measure. On this event of coverage each fixed compact set is eventually in the untapered interior of the same dilated ball. On the complementary event of no coverage, every fixed compact set is eventually outside all supports. Thus the initial fields converge locally with derivatives to a mixture of the periodic law with weight $p$ and the zero field with weight $1-p$. The energy and mean squared gradient converge to $p$ times their periodic values. In particular the scale condition holds eventually and the normalization stays positive.

The initial convergence is also in the weighted norm of Theorem D by domination. Its stability estimate (4) gives local $L^2$ convergence of the evolved fields, uniformly in time. The uniform spatial gradient and half-Hölder bounds upgrade this to local uniform convergence of velocities and gradients: a pointwise velocity discrepancy persists on a ball by the common Lipschitz bound, and finite differences estimate gradients with a uniform square-root remainder. Hence the two-point functions of every fixed linear combination of $u$ and $N(u)$ converge at every lag, by bounded convergence.

For clarity, this passes the sharp band test as follows. Positive finite spectral measures of those combinations converge weakly to the corresponding mixture measures by the continuity theorem for characteristic functions, using convergence of total masses at zero lag. If the limiting mass is zero the assertion is immediate. The signed input is a difference of such measures by polarization. All limiting spectra are supported at radii $\kappa\sqrt j$ for nonnegative integers $j$, so neither band boundary carries mass. Weak convergence gives convergence of each band integral, and integration in time follows by the uniform variation bound. Both numerator and initial energy in the normalized gaps acquire the same factor $p$. For each fixed positive $t,\nu$ sufficiently large finite $R$ therefore preserves the strict lower bounds. The argument uses a band with nonempty interior. It makes no claim that mixing examples put nonzero mass on a sphere.

Consequently at $t=1/512$ the low-frequency comparison exceeds a factor of $13.9$ even without the extra initial scale condition. This applies also to the fixed band $1/2\le|k|\le1$. The obstruction for every finite order in [Theorem E](fixed-order.md) is qualitative and uses a different quantifier on the range of dependence. The rule (9) uses full spatial information through order three. Short time and smooth starts are essential in the proof. A small error in units of initial energy need not resolve the sign of an even smaller transfer.

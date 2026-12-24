# 1. One hierarchy and the trace kernel

Write $e$ for the unit time direction, $R=I-2ee^t$, $d=\dim_{\mathbb R}\mathfrak g>0$. Sum over four Euclidean indices. Fix a single refinement of a single matching run, a finite center $c$ and its selected phase. The same physical Ward stress $T$ is used at every distance. Use the dimensionless radius $r$ in a fixed length unit. Put
$$
 u=u(r)>0,\quad L=\log(1/r),\quad
 b=11 C_{\mathfrak g}/(48\pi^2)>0,\quad
 \kappa=3d/\pi^4,\quad a=4b^2\kappa.
$$
The Casimir here is the mean squared commutator in an orthonormal basis for the submitted normalized matrix trace. Do not insert a Casimir from a different action convention.

## Hypotheses and their provenance

These are **conditional analytic implications**. For auditability the links below refer to the November target, commit c1bb5a5566b2bad9d593980d470439f815895317. They locate inputs, without certifying the deposit.

1. Use one [MatchedRefinement](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching.lean) supplied by MatchedRun.refinement. Its [continuum](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Existence.lean) includes reconstruction, ward and trace on that hierarchy. Use [finite fields, Reconstructed and TraceTest](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/CorrelationHierarchy.lean) for smooth separated correlations, simultaneous permutation symmetry, identity deletion and the limit below. We never use TraceTest.excludes.
2. Use the [physical stress laws](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/StressTensor.lean) for symmetry, orthogonal covariance including the tensor action, and conservation off the diagonals. The latter follows from derivativeInsertion, divergence and multilinearity in grade five, with permutation for other slots. Equivalently vary the translation window by a smooth test supported away from all insertions. No distributional Ward law at coincident points is used.
3. The refinement's [Measurement](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/Measurement.lean) gives multilinearity, $u(r)\sqrt{2bL}\to1$ with [oneLoopBeta](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/FormalConversion.lean), and a linear isomorphism $J_r$ onto the finite-dimensional grade-four field space. Take the series supplied by [Reference.stressUnique](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/Reference.lean). Its [leading condition](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/WardIdentities.lean) fixes the Maxwell stress. For each component and linear functional, the coordinates of $J_r^{-1}(r^4 T_{ij})$ have its power expansion in $u$, with little-oh error at each specified order.
4. Use [CorrelationExpansion.stressExpansion and shapeDerivatives](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/Correlations.lean). Even [derivative order zero](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/Asymptotics.lean) controls values uniformly in the center. With fixed frame inputs the expansion at points $c+rx_i$ has coefficients independent of center, phase and radius and error $O_K(u^{N+1})$ through order $N$ on each compact separated shape set $K$. The analogous derivative bounds allow fixed shape derivatives. No derivatives in $r$ of the frame, coupling or error estimates are assumed.

Only items 1–4 on this one hierarchy are used. The interactions tested below do not depend on identifying the submitted graph scheme with conventional perturbation theory. The standard perturbative calculation in [section 2](2-packet.md) is a separate comparison.

## Passing from labels to a physical kernel

Expand the inverse-frame stress vectors one order further than required and truncate. Testing a finite coordinate basis in the dual gives a vector error $O(u^{N+1})$. In each physical correlator expand the insertions in the fixed basis using exact multilinearity. Its finitely many basis correlations are uniformly bounded with the stated expansions. Multiply and collect powers. This handles the moving labels without assuming the stress is a single multiplicatively renormalized coordinate.

Let $\theta=T_{ii}$ and $\Theta=\theta-\langle\theta(0)\rangle {\bf1}$. Use
$$
 P_r(x,y)=r^8\langle\Theta(c+rx)\Theta(c+ry)\rangle,\qquad
 F(r)=P_r(-e/2,e/2)\quad(c=0).
$$
At fixed bounded centers, centering costs $O(r^8)$ by identity deletion and smoothness of the one-point functions, hence less than any fixed power of $u$. The same applies to subtracting the disconnected product. Work first with the raw trace. Its expansion coefficients are rotation invariant by tensor covariance at the origin. They are translation invariant in **shape** because a common translation by $q$ amounts to replacing the center by $c+rq$, and item 4 is uniform even for this moving center. Compare the two expansions power by power, dividing by successive powers of positive $u$. Thus each coefficient depends only on $|x-y|$. This argument uses no exact translation theorem for an arbitrary phase.

By TraceTest.shortDistance, $L^2 F(r)\to\kappa$. Consequently $F/u^4\to a$. For a fixed shape of distance $\lambda>0$ use the symmetric pair, for which the scaled value is $\lambda^{-8} F(\lambda r)$ and $u(\lambda r)/u(r)\to1$. Uniqueness of coefficients eliminates orders zero to three and gives order four exactly. By the uniform remainders, for every compact set of separated shapes,
$$
 P_r(x,y)=a\,u^4 |x-y|^{-8}+O_K(u^5).
$$
At arbitrary finite order the radial coefficients and estimates also apply to the uncentered and connected kernels. Uniformity follows from the estimates on the original compact, not from pointwise regular variation alone. Using the phase-independent expansions gives the same coefficients in each phase, with raw stress moments uniform in the phase. All results below already hold on the selected phase.

The sector of dimension four in this argument refers to field weight, with no claim of four independent field labels. No existence or conventional identification of this hierarchy is proved here.

# 1. Normalized insertions on a single hierarchy

Fix one admitted compact gauge group with simple Lie algebra, $d=\dim_{\mathbb R}\mathfrak g$, and the trace inner product $-\operatorname{ReTr}(AB)/(n+1)$ of its matrix realization. Let $C_{\mathfrak g}$ be the sum of squared commutator norms of all ordered basis pairs divided by $d$ in an orthonormal color basis. Set
$$
 b=\frac{11 C_{\mathfrak g}}{48\pi^2},\qquad
 \Omega=2\pi^2,\qquad L=\log(1/r),\qquad u=u(r)>0,\qquad u\sqrt{2bL}\longrightarrow 1 .
$$
Use dimensionless lengths in a fixed unit, $r\downarrow0$, and the canonical ordered scalar
$S=\sum_{a,i,j}F^a_{ij}F^a_{ij}=2\sum_{a,i<j}(F^a_{ij})^2$.
In free moments local products are Wick products. A product coefficient is always for **separated** inputs, with the second input at the fusion center. The identity and $S$ are different outputs.

## Inputs from the submitted target

The following are hypotheses throughout. The links specify the November target precisely. This argument neither certifies that deposit nor constructs a matched run.

* Use one [MatchedRefinement](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching.lean) of YM-D16, including its continuum, measurement, reference, correlations and operatorProducts on the **same** hierarchy. Fix a phase. Use [ContinuumLimit](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/Existence.lean), [Reconstructed and TraceTest.shortDistance](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/CorrelationHierarchy.lean) for finite cutoffs, smooth separated moments, permutation, deletion of units and the centered short-distance limit below. We do not use any exclusion or mass-gap assertion.
* Use [StressWardLaws](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/StressTensor.lean) for the physical symmetric tensor $T$. It is orthogonally covariant and divergence free at separation by derivativeInsertion and divergence. The window flux is **minus** the integral against the gradient of a cutoff equal to one at one insertion. Thus the outward translation flux is **plus** the derivative in that insertion. Smooth radial windows tending to the ball give the sphere formula with the other insertion outside.
* Use [Measurement](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/Measurement.lean) including the coupling law above, multilinearity, unitInsertion, and frameEquivariant under signed coordinate permutations. The frame $J_r$ is common to all shapes. The latter law needs only one compatible Ward action and applies also to the physical tensor since every such action obeys the tensor law.
* Use [stressExpansion and shapeDerivatives](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/Correlations.lean) at every fixed required order. Denote the formal inverse-frame expansion of $r^4T_{ij}$ by $P_{ij}(u)$, the [Ward stress series](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/PerturbativeMatching/WardIdentities.lean). This includes the stress corrections at the input. Inserting just the order-zero tensor at all orders would change the question. The zeroth-order moments for equal cutoffs are the Maxwell ones by [the raw frame tree condition](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/MSPositionFrame.lean) and identity leading conversion. The [ordinary exterior OPE](3-product.md) is a further input, used below even for the large sphere estimate.

Write $\langle\cdots\rangle_X$ for the resulting **formal** moments of labels at fixed shapes. In finite dimension the stress expansion against a dual basis, taken one term further, gives vector error $O(u^{N+1})$ through order $N$. Multiplication into the expansions of fixed basis moments is justified by exact multilinearity and uniform boundedness on separated compacts. This works for each fixed number of shape derivatives, including order zero. A common shape translation by $q$ changes the physical center from $c$ to $c+rq$. Uniformity in the center and uniqueness of the coefficients imply formal translation invariance. We use orthogonal covariance of physical stress moments at center zero. No full orthogonal equivariance of $J_r$ is required.

## Scalar multiplicity and free tests

By [Admissible](https://github.com/yang-mills-group/OpenAI-YM-20261104/blob/c1bb5a5566b2bad9d593980d470439f815895317/lean/YangMills/FreeFields.lean) each jet of order $j$ has weight $2+j$. Through weight four a linear term, including a differentiated one, has no invariant color covector. Indeed the on-shell constraints are color blind and a compact simple algebra has no fixed adjoint vector. The only nonconstant possibility is a pair of undifferentiated curvatures. The invariant color bilinear form is unique up to scale by simplicity of the complexified algebra. Independent coordinate sign reversals force the two unordered spacetime pairs to agree, and permutations identify their coefficients. Hence the fixed line at **exact** weight four is $\mathbb C S$. The orientation-odd scalar is excluded. Write $\pi_S$ for averaging the signed permutation action at weight four and reading the coefficient of $S$. In particular $\pi_S(S)=1$.

The Maxwell curvature covariance in unordered pairs is the exterior square of $I-2\hat z\hat z^t$, divided by $\pi^2 |z|^4$ and diagonal in color, by twice differentiating $1/(4\pi^2 |z|^2)$. Orthogonality gives
$$
 G_0(z)=\langle S(z) S(0)\rangle_0
  = \frac{2^2\cdot 2\cdot 6d}{\pi^4 |z|^8}.
$$
The separated $SSS$ tree is zero. Wick pairings must form a triangle. Each color trace contains the trace on two-forms of a product of three induced reflections, up to scalar factors. This product anticommutes with the invertible Hodge star in four dimensions because the determinant is negative, so its trace vanishes.

## The physical trace eliminates the frame amplitude

Let $\theta=\sum_i T_{ii}$, $m=\langle S\rangle_X$, $S_0=S-m{\bf1}$. The formal one-point of $P_{ij}$ vanishes since the physical one-point multiplied by $r^4$ is flat to all powers of $u$. Axis equivariance and the preceding multiplicity argument give
$$
 \sum_i P_{ii}(u)=t(u) S_0,\qquad
 G(x,y)=\langle S_0(x)S_0(y)\rangle_X .
$$
Here $m(0)=0$ by Wick ordering. Put
$$
 D_r(x,y)=r^8\langle\theta(rx)\theta(ry)\rangle,\qquad
 W_{ij,r}(z;x,y)=
 \frac{r^{12}\langle T_{ij}(rz)\theta(rx)\theta(ry)\rangle}{D_r(x,y)}.
$$
The formal series of $D_r$ is $t^2G$. At $x=-e/2,y=e/2$ for a unit vector $e$, $L^2 D_r\to 3d/\pi^4$. Centering makes a flat difference by smooth one-points. Therefore the leading coefficient is $a u^4$, with $a=12 b^2 d/\pi^4$. Since $G_0$ is nonzero,
$$
 t=t_2u^2+O(u^3),\qquad t_2^2=b^2/4 .
$$
This fixes the order and magnitude without choosing a sign. On any compact of separated shapes the denominator divided by $u^4$ has leading term $a|x-y|^{-8}$ bounded away from zero. Division, also for fixed shape derivatives, gives
$$
 W_{ij}(z;x,y)=\frac{\langle P_{ij}(z) S_0(x)S_0(y)\rangle_X}{G(x,y)},
 \qquad \sum_i W_{ii}=\frac{t\langle S_0(z)S_0(x)S_0(y)\rangle_X}{G(x,y)}
 = O(u^3).
$$
Here and below a missing subscript $r$ on $W$ means its formal expansion. This is the cancellation used later. The separated three-scalar tree is essential for the last bound. Both $G$ and $W$ inherit physical rotation covariance by division, even when the individual frame labels have only signed-axis symmetry.

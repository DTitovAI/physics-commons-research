# 1. A translated Gaussian feature at a time cut

## 1.1. State class and conventions

Work on the four-dimensional cubic lattice with spacing one. On every positive link take a unit quaternion, with inverse for reverse traversal. Matrix trace divided by two is the real part of the quaternion. For an elementary plaquette $p$ write $P_p=\operatorname{Re}U_p$. Take the Wilson law with Haar reference and weight
$$
                    \exp\big(\beta\sum_p P_p\big),\qquad \beta=\beta_W=2b .
$$
Each unoriented face occurs once. We work in any direct local limit of periodic rectangular boxes with all periods tending to infinity at **fixed** $\beta$, or almost every component under the full lattice translation group of such a limit. In a component take all expectations in that component. Constants in the estimates below are uniform over these choices. For a random quaternion use $|\cdot|$ for Euclidean length and $\|\cdot\|_p$ for its probability norm. Write $r=\beta^{-1/2}$, and take $\beta\ge1$.

Here are details of reflection positivity, including the enlargement needed for the estimates below. The starting point is [Yu, issue 4594, section 2](https://raw.githubusercontent.com/hmyuuu/OP/8bdff4f10e22a063d820ef467ec957f3a7aea78a/problems/PC-141-YM-C6/proof.md). The auxiliary space and deletion of factors are related to [Yu, issue 4684](https://github.com/OpenRSI-Foundation/physics-commons/issues/4684) and [our issue 6476, section 1](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/1-transfer.md).

A limit exists along subsequences by compactness. It is translation invariant, invariant under vertex gauge transformations and satisfies finite-set Gibbs resampling. For the latter, the finite conditional expectation of a continuous local function is continuous in its finite exterior data, so the identity against local tests passes to the limit. Bounded approximation gives the general identity.

Choose **any** coordinate as time. For a finite interval, transport the spatial links along the time lines to slice zero. Equivalently, set temporal links equal to one there by a gauge transformation equal to the identity at time zero. Call the resulting spatial sequence $X_j$. In finite volume one can do this except at a distant seam. Integration of the remaining temporal links inserts the orthogonal projection onto spatial vertex-gauge invariants at that seam. The transfer kernel away from the seam, in quaternion coordinates $x_e,y_e$, is
$$
 V(x)\prod_e e^{\beta x_e\cdot y_e} V(y),\qquad
 V(x)=\exp\big((\beta/2)\sum_{p\ {\rm spatial}}P_p(x)\big).
$$
The product kernel is positive by its power series, and with both $V$ factors it commutes with the gauge projection. Thus the seam projection can move in any interval free of insertions. This gives stationarity and reflection invariance in the limit, including for the spatial entries in this gauge. Equivalently the residual gauge at the reference plane is Haar averaged, so a change of reference leaves the joint spatial law unchanged.

For reflection at a site plane, gluing at the shared slice gives a nonnegative form. For reflection halfway from slice 0 to 1 the near crossing kernel can have **any finite set of its factors removed**, leaving a positive kernel. At the far cut use the ordinary positive kernel with the commuting projection, or integrate a shared slice with the orthogonal projection on that slice. The two cuts can be of different types for odd periods. Integrating reflected half-products against these kernels gives nonnegativity by the tensor product of positive forms. The resulting local inequalities pass to the limit. In particular, writing $\theta_1$ for reflection exchanging 0 and 1, $x,y$ for the coordinates on the chosen links at times 0 and 1, and $G$ for any bounded cylinder on times at least 1, the following form is positive:
$$
             \mathbb E e^{-\beta x\cdot y}\overline{\theta_1 G}\,G\ge0 . \tag{1}
$$
The notation $\theta_1 G$ means pullback. For the site form denote time reversal around 0 by $\theta_0$.

## 1.2. Components

We give details since a component need not be obtainable by the same periodic boundary procedure. Let $\mathcal I$ denote the translation invariant sigma field of the original law. Every bounded invariant function can be approximated in $L^2$ by uniformly bounded cylinders arbitrarily far in the positive time half. Approximate first by a local function and translate it far away. This also proves invariance of such a function under any finite set of site gauge changes, as the measure is gauge invariant. The approximants can therefore be averaged over the finitely many vertex groups of their supports. This preserves the approximation. Gauge-invariant cylinders on that half can be evaluated there using only the temporal-gauge slices of that half.

Each reflection preserves $\mathcal I$. Positivity with no deletions, applied to these approximants, makes the reflection a positive unitary involution on invariant functions, hence the identity there. For a bounded invariant multiplier $w$, multiply the half-space test by its far approximants and pass to the limit by boundedness. This inserts $|w|^2$ in the original positive form, also in (1), since the deleted weight is bounded at fixed support and coupling. Thus all these inequalities hold conditionally on $\mathcal I$. The same approximation with one multiplier proves conditional reflection invariance and stationarity of the slice law using the corresponding unconditional symmetries. In detail, the translated or reflected gauge-invariant multiplier represents the same invariant variable. Its action on the slices agrees with evaluation on the original fields. Multiplication of the original Gibbs identities by the far approximants gives conditional Gibbs resampling, and similarly local gauge invariance. A countable dense class of continuous cylinder tests, all finite sets and all coordinate directions suffice simultaneously. We use the usual disintegration into translation-ergodic components. No extremality for the full Gibbs specification is inferred.

## 1.3. Exponential moment bound

In the auxiliary site space the norm of a time-zero function is its ordinary $L^2$ norm. For future cylinders the site inner product is $\langle F,G\rangle_0=\mathbb E\overline{\theta_0 F}\,G$. A step forward induces a positive selfadjoint contraction $T$ on the completion after quotient by the null space. Indeed symmetry and Cauchy–Schwarz give $\|T^m F\|_0^2\le\|F\|_0\|T^{2m}F\|_0$ before quotient, and iteration uses boundedness of cylinders. Nonnegativity follows from the link reflection. A time-zero multiplier $M_g$ has norm at most $\|g\|_\infty$ by inserting the remaining nonnegative square $\|g\|_\infty^2-|g|^2$ in the site form.

For every deterministic real vector $u$ on any finite set of spatial link coordinates we claim
$$
 \|M_{\exp(u\cdot x)}T M_{\exp(-u\cdot x)}\|\le e^{|u|^2/(2\beta)},\qquad
 \mathbb E e^{u\cdot(X_0-X_k)}\le e^{k|u|^2/(2\beta)} . \tag{2}
$$
Only the selected coordinates enter the dot product. To prove this use unit vectors
$$
 \phi_x(z)=(2\beta/\pi)^{D/4}e^{-\beta |z-x|^2}\qquad(z\in\mathbb R^D),
$$
where $D$ is the number of real coordinates. Their inner product is $e^{-\beta |x-y|^2/2}$. Since $|x|^2=|y|^2$ is the number $m$ of selected links, a translation in the feature space gives
$$
 e^{\beta x\cdot y+u\cdot(x-y)}
 = e^{\beta m+|u|^2/(2\beta)}\langle\phi_x,\phi_{y+u/\beta}\rangle .
$$
Use the deleted form (1) with the two future test functions shifted forward by one and tensored with these features at the cut. Cauchy–Schwarz in that form bounds the tilted matrix element between $F,G$ by
$$
 e^{|u|^2/(2\beta)}
 \langle F,TF\rangle_0^{1/2}\langle G,TG\rangle_0^{1/2}.
$$
Indeed in each diagonal term either both features have been translated or neither has, so the original kernel is restored. One may first integrate finite-dimensional feature projections and pass by bounded convergence. This proves the first inequality in (2). Take its $k$-th power, cancel consecutive multipliers and use the unit constant vector at both ends for the second.

In particular for a coordinate strip of sides one and $k$ in any orientation,
$$
                  \|U_{1\times k}-1\|_p\le C_p r\sqrt k,\qquad 1\le p<\infty. \tag{3}
$$
Indeed take the long direction as time. The chord is the distance between one spatial link at two slices. Optimize (2) in each coordinate with either sign and integrate the resulting Gaussian tails. This also supplies all finite moment bounds for one plaquette. Equations (2)–(3) concern the auxiliary law. The eventual mass estimate uses the gauge-invariant centered plaquette itself.

[Curvature and integration by parts](2-curvature.md)

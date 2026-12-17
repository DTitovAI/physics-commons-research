# Determining a spin-glass metastate by its average and a criterion for deterministic self-overlap

Denis Titov · Independent researcher

## 1. Setting and results

For [PC-3543](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3543) take Ising spins on $\mathbb Z^d$ at $0<\beta<\infty$, with Hamiltonian convention $-J_X\sigma_X$ for $\sigma_X=\prod_{i\in X}\sigma_i$. The $J_X$ are independent with translation-invariant product law $\nu$ and $\sum_{X\ni0}\mathbb E|J_X|<\infty$. All finite nonempty sets are allowed. In the flip-symmetric version all even nonempty sets are allowed and the sampled **Gibbs states themselves** are flip symmetric. Each allowed law has nontrivial support with no isolated points. Use translation-covariant metastates with finite-change covariance. The only almost-sure version of the latter used here is that replacing any finite set of bonds by independent samples pushes the conditional law of $\Gamma$ forward by
$$ T_h\Gamma(f)=\Gamma(f e^{\beta\sum h_X\sigma_X})/\Gamma(e^{\beta\sum h_X\sigma_X}),\qquad h=J'-J. \tag{1} $$
Here and below equality of kernels is up to disorder null sets. In particular, with singular disorder we do not assume that a fixed translation of the entire disorder law is absolutely continuous. The resampling formulation follows from finite-change covariance on common full-measure fibers, as in [Read, Sections II and IV](https://arxiv.org/abs/2406.13071).

Let $\rho_J=\int\Gamma\,d\kappa_J(\Gamma)$ be the metastate-averaged state (MAS).

**A. Reconstruction, all dimensions.** Two such metastates with the same $\rho_J$ for almost every $J$ coincide. In fact one can recover every finite-window law of the random probability table from the response of its average to changes of the couplings in that window.

**B. Fluctuation test, all dimensions.** Any two different metastates have a finite list of coupling shapes and a finite binning of their values for which a conditional, centered log-normalization difference on cubes has a nondegenerate Gaussian limit at square-root volume scale. The statistic is defined in (4). This conclusion needs no second-moment bound on the full list of couplings.

**C. Boundary criterion.** Put
$$
 c_X=\min\{2\beta\,\mathbb E|J_X|,\ 2\beta|\mathbb E J_X|+\beta^2\operatorname{Var} J_X\},
 \qquad B(V)=\sum_{X\cap V\ne\varnothing,\ X\not\subset V} c_X.
$$
With infinite variance use the first bound. If along some sequence of cubes $V$ with side tending to infinity
$$ B(V)=O(\sqrt{|V|}), \tag{2} $$
there is at most one covariant metastate of the stated kind. In particular the pure-state Edwards–Anderson parameter $q_{\rm EA}(\Gamma)$ of the question is deterministic even without assuming indecomposability. Uniqueness of a probability kernel does not say it is a point mass or that the Gibbs state is unique.

For example (2) holds in $d\le2$ if $\sum_{X\ni0}\operatorname{diam}_\infty(X)c_X<\infty$. A set of diameter $s$ crosses a cube of side $L$ only from an inner layer of thickness $s$, of size at most $2ds L^{d-1}$. Summing over inside sites overcounts harmlessly. The variance option allows slower decay than an absolute first spatial moment for centered couplings. Section 6 gives a sparse one-dimensional example outside the spatial moment test even for the variance cost.

The entire question remains open beyond our conditions. For example, ordinary nondegenerate short bonds alone force $B(V)$ to grow at least as the surface area in $d>2$. We also give a [separate all-dimensional pressure criterion](pressure.md).

## 2. Reconstruction

Fix a finite spin window $U$. Write $S$ for all allowed interactions contained in $U$ and fix typical outside couplings. By disintegration and (1), for a typical reference vector $j$ inside, replacing it by $k$ transports each of the two kernels by (1) for product-almost every $k$. If the two MASs agree almost surely, for each $X\in S$ the expectations under the two reference kernels of
$$ T_{k-j}\Gamma(\sigma_X) $$
agree for almost every $k$. These functions of $k$ after averaging are real analytic on the whole finite-dimensional real space. On a compact real box the finite exponential denominator has a uniform positive lower bound for every probability table, and in a sufficiently small complex neighbourhood stays uniformly away from zero. Continuity first gives equality on the product support. The one-variable identity theorem applied successively in each coordinate then gives equality everywhere, since each support has a finite accumulation point.

These are the partial derivatives divided by $\beta$ of the respective expectations of $\log\Gamma(\exp(\beta\sum_{X\in S}(k_X-j_X)\sigma_X))$. Both vanish as log functionals at $k=j$. Hence the expectations of the logs agree at every tilt. The Walsh monomials together with the constant span all functions on $U$, or all even functions in the symmetric case. Adding a constant to an exponent shifts both logs by that constant. Take the exponent $\log(1+t f)$ for any such function $f$ and $|t|\,\|f\|_\infty<1$. The resulting identity for the averages of $\log(1+t\Gamma(f))$ equates every moment of $\Gamma(f)$. Polarization and polynomial approximation on the compact simplex give equality of the two laws of the spin probability table. For symmetric states the table on flip orbits determines the entire table, since opposite configurations have equal mass. Intersect over countably many windows. Finite-window projections determine the law of a measure on spin configurations, which proves A.

The input is equality as a function of almost every disorder, not the barycenter of an arbitrary ensemble at a single isolated disorder. This distinction is important for the issue discussed in [Read, VII.D](https://arxiv.org/abs/2406.13071).

**Second derivation by a moment recursion.** Write $m_X=\Gamma(\sigma_X)$, $m_\varnothing=1$. For a list $I=(X_1,\ldots,X_k)$ of allowed sets let $M_I$ be the kernel mean of $\prod_i m_{X_i}$ as a function of the replacement couplings. At any tilt we have
$$
 k M_{I,Y}=\sum_{i=1}^k M_{I[i\mapsto X_i\triangle Y]}
   -\beta^{-1}\partial_{k_Y} M_I .
$$
Here $I,Y$ means append one entry, $k_Y$ is the new coupling value and an empty entry is removed. Indeed the response of $m_X$ is $\beta(m_{X\triangle Y}-m_X m_Y)$. The algebra of even sets is closed under symmetric difference. Starting at the first moments, known as analytic functions, this determines all higher joint moments, including repeated entries. There is no need to recover any off-diagonal pure-state overlap.

## 3. A finite observation that detects a difference

Write $\Delta$ for expectation over the first kernel minus expectation over the second. For endpoints differing in a finite list put
$$
 F(J,J')=\Delta_{\kappa_J}\log\Gamma(e^{\beta\sum (J_X'-J_X)\sigma_X}).
 \tag{3}
$$
The notation means the difference of two integrals of the log. By (1) this is an additive cocycle along successive independent replacements. In particular it is antisymmetric. Its absolute value is at most $2\beta\sum |J'_X-J_X|$ on the changed list.

If the kernels differ, for some single bond $X$ one has $F(J,J^{X})\ne0$ with positive probability, where a superscript resamples the named bond or list. Otherwise for each $X$, fixing a typical $J$, the analytic function of the replacement value vanishes on its support and hence everywhere. Differentiation at the original value gives equality of the MAS on $\sigma_X$. Applying this for all $X$ contradicts A.

Choose a finite list of shapes with a unique anchor per translate (lexicographically least site), and at each anchor observe only a finite partition of the vector of these couplings. Write $Y_x$ for this observation. Use the same list and partition at every site, ignoring zero-probability atoms. Thus $Y_x$ are iid. For finite sets of anchors $A$ write $J^A$ for independent replacement of all chosen couplings anchored there, and set
$$
 G_A=\mathbb E[F(J,J^A)\mid Y_A]. \tag{4}
$$
This has mean zero by exchange of endpoints. There is a choice with $G_W$ nonzero in $L^2$ on a fixed finite cube $W$. Here is a justification of the finite detection step.

First observe all couplings of a finite list $S$ exactly and write $g_S(J_S)=\mathbb E[F(J,J^S)\mid J_S]$. For $X\in S$,
$$
 g_S(J_S)-g_S((J^X)_S)
 =\mathbb E[F(J,J^X)\mid J_S,J'_X].
$$
Indeed complete both to the same independent third choice of all entries of $S$, with the same outside. If all such $g_S$ were zero, exhaustion and integrable conditional expectation convergence would force the single-bond difference to vanish. Enlarge a detecting list to all selected shapes on a finite cube. This preserves detection because conditioning a larger $g$ on the smaller list gives the smaller $g$. To see this, replace the smaller list first. The remaining increment is independent of the original smaller list and centered. Finally refine finite partitions of the entire cell vector along a countable generating sequence. Conditional expectations converge in $L^1$, so some finite partition detects a nonzero difference. After binning the conditional mean on a fixed finite cube is bounded, even for unbounded integrable disorder. This gives the assertion.

## 4. Gaussian fluctuations after binning

Use the detecting list and partition. The family $G_A$ is consistent under conditional expectation by the same replacement argument. In particular if a cube $Q$ contains $n$ disjoint translates of $W$, then
$$ \operatorname{Var}G_Q\ge n\operatorname{Var}G_W $$
by orthogonality of the centered projections onto their independent observation fields. The ratio of variance to volume has positive lower limit on large cubes.

Order the anchors lexicographically. For $x\in Q$ write $P_Q(x)$ for the earlier sites of $Q$. The difference in the martingale revealing the bins in this order is exactly
$$
 D_{Q,x}=\mathbb E[F(J,J^{\{x\}})\mid Y_{P_Q(x)\cup\{x\}}].
$$
Indeed replace the cell at $x$ first and then the earlier cells. The second term conditional on these bins is $G_{P_Q(x)}$, since the replacement at $x$ is fresh. The first has conditional mean zero before revealing $Y_x$ by exchange of the two copies at $x$. All these differences are bounded by a common finite constant using (3) and the maximum of the conditional first moments over the finitely many positive-mass bins of the changed cell.

Here is a direct limit argument. For $R\ge1$ define $D_x^R$ by the same formula using the entire lattice past within sup distance $R$ and site $x$. Let $D_x^\infty$ use the full past and the site. These are bounded, translation stationary, and $D_x^R\to D_x^\infty$ in $L^2$ by conditional expectation convergence and boundedness. For a site whose $R$-box lies inside $Q$, the observation fields for these three differences (finite range, cube, full past) are nested, whence
$$ \|D_{Q,x}-D_x^R\|_2\le\|D_0^\infty-D_0^R\|_2. $$
For different $x$ the errors are orthogonal, since each is measurable through $x$ and centered conditional on the entire strict past. Thus
$$
 \limsup_{Q\uparrow\mathbb Z^d}
 |Q|^{-1/2}\big\|G_Q-\sum_{x\in Q}D_x^R\big\|_2
 \le \|D_0^\infty-D_0^R\|_2. \tag{5}
$$
Only the growing side length matters here.

For fixed $R$ take disjoint cubes of fixed side $k$ with gaps $2R+1$. The sums over them are iid by independence of the bins. A sum over one cube has variance $k^d\|D_0^R\|_2^2$ by the same orthogonality. The elementary iid central limit theorem gives the Gaussian limit for the retained sum divided by $\sqrt{|Q|}$ with variance $(k/(k+2R+1))^d\|D_0^R\|_2^2$. The omitted part has normalized variance equal to the omitted volume fraction times $\|D_0^R\|_2^2$, tending to zero in the successive limits of large $Q$ and then large $k$. Finally take $R\to\infty$ in (5), for example by testing bounded Lipschitz functions. The full limit is normal with variance $\|D_0^\infty\|_2^2$. The same estimates on norms give convergence of the normalized variances, so this variance is positive by the disjoint translates of $W$. This proves B without any mixing hypothesis on the random Gibbs measure.

## 5. Cutting the boundary

Fix a cube $Q$ of anchors and a cube $V$ containing the supports of its selected interactions. We claim
$$ |G_Q|\le 2B(V)\quad\text{almost surely}. \tag{6} $$
The conditional averaging is essential to the variance option in this estimate.

Start at $J$ or $J^Q$ and delete crossing interactions one at a time, taking precisely the same list at both endpoints. Define the kernels after deletion by pushing forward through the tilt, whether or not zero belongs to the coupling support. For one crossing bond with value $u$ the change of log normalization in each state is the negative of
$$ \phi(u)=\log\widehat\Gamma(e^{\beta u\sigma_X}), $$
where $\widehat\Gamma$ is the state after deleting this bond and the earlier ones. Conditional on all other couplings, the **law** of this deleted state does not depend on $u$. This follows by independently resampling $u$, using (1) for both typical endpoints, and undoing it by deletion. The preceding deletions commute with this operation. The same argument applies at the second endpoint after fixing also the original internal samples. In particular conditioning on $Y_Q$ leaves the crossing value independent of the deleted kernel.

Now $\phi(0)=0$, $|\phi'|\le\beta$ and $0\le\phi''\le\beta^2$. The absolute conditional expectation of the log change is bounded both by $\beta\mathbb E|J_X|$ and, by Taylor expansion at its mean, by $\beta|\mathbb EJ_X|+\beta^2\operatorname{Var}(J_X)/2$. The difference of the two kernel averages therefore costs at most $c_X$ on each endpoint. The signed average is taken before the absolute value for this estimate.

The sum over crossing bonds converges absolutely almost surely and in mean by the short-range assumption for finite $V$. Finite deletions converge to the full deletion as tilts with uniformly converging exponents for each typical disorder. The log normalization for the remaining internal change is bounded by the integrable right side of the estimate after (3). After full deletion the distribution on $V$ is the same finite-volume Gibbs law for every starting state. Indeed its conditional distribution given the exterior is obtained by cancelling the crossing factors in the Gibbs specification. Thus the difference of the two internal log responses at the cut is zero. Add the two endpoint costs using the log-normalization identity for successive tilts, obtaining (6). No covariance assertion for a change of infinitely many bonds was used.

Choose $V$ along (2) and $Q$ the concentric cube trimmed by a fixed margin containing the selected shape radii. Then $|Q|/|V|\to1$. Bound (6) would keep the variables in B divided by $\sqrt{|Q|}$ in a common compact interval. This contradicts the unbounded support of any nondegenerate Gaussian. It follows that the two kernels coincide.

For clarity, if $q_{\rm EA}(\Gamma)$ were random, split at a deterministic threshold of probability strictly between zero and one. We use the within-state result of [Newman, Read and Stein, Theorem 1](https://arxiv.org/abs/2207.10208), as in the question. The event is translation invariant and unchanged by finite tilts. Indeed for a pure state the change of its spin expectation at $x$ is a covariance with a bounded local density divided by its mean. This tends uniformly to zero outside growing boxes by tail triviality and reverse martingale convergence of the conditional expectation of the density given the exterior. Squaring and spatial averaging preserves the limit. A finite tilt preserves purity and transports the pure decomposition with strictly positive bounded reweighting. Thus the common pure self-overlap is invariant. This argument concerns the pure-state self-overlap, not the squared magnetization of a mixture.

The conditional probability of the threshold event given $J$ is translation invariant and hence constant by ergodicity of the product disorder (cylinder functions on widely separated finite lists are independent). Restricting and normalizing the kernel on the event and its complement therefore gives two distinct covariant metastates for the **same** disorder law. This contradicts uniqueness. Equivalently, uniqueness forces extremality and one can invoke [Read, IV, Corollary 3](https://arxiv.org/abs/2406.13071). This proves C.

## 6. Scope and examples

In one dimension take independent centered Gaussians on the pairs at distances $r=2^j$, $j\ge1$, with variances $r^{-1/2}$. Give every other allowed translation shape $S_n$ independent centered Gaussian couplings of standard deviation $2^{-n}/(|S_n|(1+\operatorname{diam} S_n))$ for a fixed enumeration starting at 1. The first absolute moments per site are summable. The sparse contribution to $B([1,L])$ is at most
$$ 2\beta^2\sum_j \min(L,2^j)\,2^{-j/2}=O(\sqrt L) $$
by two geometric sums. The spatial moment of $c_X$ itself diverges, so this reaches the borderline of (2) outside the simpler moment test. The first absolute moment bound alone on the crossing terms would give order $L^{3/4}$.

In two dimensions one can take centered Gaussian pair interactions on every displacement $z\ne0$ of standard deviation $(1+\|z\|_\infty)^{-5/2}$ and give other shapes the fast decay just described. Counting $8r$ displacements at radius $r$ shows short range, divergence of the absolute spatial moment, and convergence of the variance spatial moment. All allowed finite sets can thus have strictly positive variance, including in the symmetric case. Conversely, changing the one-dimensional sparse variance to $r^{-1/3}$ preserves short range but violates (2) already at dyadic sizes.

## 7. Comparison and limitations

* [Newman, Read and Stein, Theorem 1 and remarks](https://arxiv.org/abs/2207.10208) give the common value within one sampled Gibbs state. [Read, IV and VII.D](https://arxiv.org/abs/2406.13071) covers extremal metastates and discusses how much information the MAS contains. A recovers the whole kernel from the disorder-dependent MAS for the fully mixed interaction family. Pointwise nonuniqueness of arbitrary mixtures does not obstruct reconstruction across a product set of changes.
* [Arguin, Newman, Stein and Wehr, Theorem 4.2 and Corollary 4.3](https://arxiv.org/abs/1403.1208) obtain a fluctuation bound and equality of metastate-averaged bond expectations in the two-dimensional nearest-neighbour problem. Our proof follows the Aizenman–Wehr fluctuation approach developed there. We use a finite observation of a log response, reconstruction from all allowed cluster monomials and a conditional boundary estimate for infinitely many crossing interactions. Nearest-neighbour models with all other couplings absent do **not** meet the reconstruction hypothesis. [Newman and Stein](https://arxiv.org/abs/2407.17506) study free-energy fluctuations between incongruent states using restrictions by overlap. Our statistic averages the log over entire kernels and projects onto finitely many types of binned disorder.
* Local pressure comparisons from our [PC-4160 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810) suggested testing finite changes before averaging over components. None of its claims on arrays are used. The limit here concerns independent disorder observations. We do not assume an atomic pure-state decomposition, replica symmetry breaking, Gaussian components or ergodicity of a metastate.
* I request review of the written arguments, in particular the distinction between almost-sure resampling and arbitrary disorder shifts, and the cancellation at the cut. The references above do not certify novelty. The result does not settle unrestricted PC-3543.

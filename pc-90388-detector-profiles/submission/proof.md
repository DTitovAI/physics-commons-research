# Inhomogeneous detectors and alternating reflections in stable pure-state tomography

Denis Titov · Independent researcher · [PC-90388](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90388)

## 1. Two obstructions

Let $H$ be an infinite-dimensional separable complex Hilbert space. Use surjective unitaries $U_j:H\to L^2(X_j,\mu_j)$ with standard nonatomic probability outputs. This is the real-line problem under the usual changes of measure with a positive square-root weight, which preserve modulus distances. Write $h_j(x,y)=\||U_jx|-|U_jy|\|_2$. Orthogonal unit vectors have phase quotient distance $\sqrt2$. In both theorems we obtain orthonormal pairs with all $h_j$ as small as desired. Thus a finite inverse constant on the entire space is impossible. The unrestricted minimum in [Liehr, Omer, Pineau and Taylor, p. 3](https://arxiv.org/abs/2612.01251) remains in $\{3,4,5\}$ here.

**Theorem A (different intensity profiles).** Let $2\le m\le4$. Take closed $E_j$, with projections $R_j$ satisfying $R_jR_l$ compact for $j\ne l$. Set $F_j=E_j^\perp$, $S_j=I-R_j$, $V_j=U_j|_{F_j}$. For each output $j$ suppose there are probability densities $\rho_{jl}$ for $l\ne j$ and a further density $\rho_{j0}$ on that output such that for every bounded measurable scalar mask $a$,
$$
 V_j^* M_a V_j \equiv
 b_{j0}(a)I_{F_j}
 +\sum_{l\ne j}\big(b_{jl}(a)-b_{j0}(a)\big)
                 S_jR_l|_{F_j},\qquad
 b_{jl}(a)=\int a\rho_{jl}\,d\mu_j .                          \tag{1}
$$
Here $\equiv$ means equality modulo compact operators and the sum runs over other settings, excluding 0. Then the obstruction holds even in the orthogonal complement of any given finite-dimensional subspace. In the class specified by (1) and compact products the minimum is five, using the orthogonal Gaussian example of [#3574, §4](https://github.com/OpenRSI-Foundation/physics-commons/issues/3574) for sufficiency. In that example weakly null orthonormal sequences on each complement become independent standard complex Gaussians by joint Gaussianity, so taking all profiles one satisfies (1) by the mask argument of [#3655, examples §1](https://github.com/DTitovAI/physics-commons-research/blob/769dfb683932109e0469d3262c4f90f861ed584b/pc-90388-detector-masks/examples.md).

The case of all profiles one is my [#3655](https://github.com/OpenRSI-Foundation/physics-commons/issues/3655). Different profiles can be supported on disjoint sectors. They may also overlap or be unbounded. Section 5 proves strict enlargement even after varying the exceptional spaces and the reference measures.

Call a subspace $G$ diffuse at setting $j$ if
$$
 \sup_{v\in G,\ \|v\|\le1}\|\mathbf1_D U_jv\|_2\longrightarrow0
 \quad\text{as }\mu_j(D)\longrightarrow0.
$$
Diffuseness on a region means testing only subsets of that region. For a unit vector $x$, choose a measurable unimodular phase $\xi_j$ of $U_jx$, arbitrary at its zeros. Define the antiunitary involution
$$
 T_j(x)=-U_j^*M_{\xi_j^2} C U_j ,
$$
where $C$ is pointwise conjugation.

**Theorem B (three settings, overlapping subspaces).** Let $E_2,E_3$ be closed. Suppose both are diffuse at 1. On one fixed region of positive measure at 2 suppose $E_2^\perp$ and $E_3$ are diffuse. Suppose that for unit vectors $x$ supported at 1 on sets of arbitrarily small measure one can choose the phases so that
$$
 (I-R_3)T_3(x)|_{E_2}\quad\text{and}\quad
 (I-R_2)T_2(x)|_{E_3}\quad\text{are compact}.               \tag{2}
$$
Only existence along one such sequence is required. Then the obstruction holds. There is no prescription on limiting intensity profiles and $R_2R_3$ need not be compact. The proof in §4 uses the tangent observation of [#3577, Theorem 3](https://github.com/OpenRSI-Foundation/physics-commons/issues/3577) and constructs the required vectors by alternation. Section 5 gives a triple outside Theorem A for every choice of subspaces.

## 2. Conditional normal approximation for Theorem A

We give the changes to the [ordered array lemma of #3655, §§1–5](https://github.com/DTitovAI/physics-commons-research/blob/769dfb683932109e0469d3262c4f90f861ed584b/pc-90388-detector-masks/arrays.md). In particular a single unconditioned Gaussian comparison would be incorrect. At each setting we may first replace $\mu_j$ by the average of $\mu_j$ and all the profile measures. Dividing amplitudes by the square root of the new density gives the same (1) with the new densities bounded by $m+1$. All measures so paired are equivalent.

Each $F_j$ is diffuse at $j$. Otherwise subtract a weak subsequential limit from a bounded violating sequence, preserving the violation on shrinking sets. For the resulting weakly null sequence take limits of the finitely many squared projection norms and the total squared norm. By (1) the detector intensities converge against every bounded mask to an integrable linear combination of the profiles. Taking a subsequence whose offending sets have sufficiently small total measure and testing with their union contradicts this convergence.

Here are the array details, with inner products linear in the first variable. At fixed $N$ take bounded arrays with indices $i_1,\ldots,i_N$ of positive integers, using a fixed free ultrafilter in the order $i_N$ first through $i_1$ last. Use the Hilbert space of arrays with the resulting limit inner product modulo zero norm. The projections $P_r$ onto the first $r$ indices take weak limits over the suffix. Thus $P_0$ is the constant base and $\Delta_r=P_r-P_{r-1}$ is a martingale difference, weakly null in $i_r$ at each fixed prefix. All these projections commute with fixed bounded linear operators. Compact operators vanish off the base. There the lifted $R_l$ are orthogonal to one another. Write $R_0$ there for the projection onto their joint complement.

For reference the regular arrays used below have parameter $\zeta$ uniform on the unit sphere of $\mathbb C^{M}$, $M=N^3$. They have zero base, uniformly bounded norms and Lipschitz constants as functions of $\zeta$, and rotate by the same common phase as $\zeta$. The largest limiting root mean square replacement distance over all indices and seeds tends to zero. For this distance use a second index immediately after the replaced one, with all others including the suffix shared. The common suffix weak projection decreases the distance and the copies of $P_rx$ then have limiting cross product $\|P_{r-1}x\|^2$ by the iterated limits. Hence
$$
 \sqrt2\|\Delta_r x\|\le\text{replacement distance at }r.
$$
Fixed linear projections preserve the small-distance property. A pointwise Lipschitz rule followed by subtraction of the base also preserves it, by comparing the two copies before base subtraction.

For a finite such tuple $x_a$ in $F_j$ the joint output law tested against bounded Lipschitz functions is approximated, in seed probability as $N$ tends to infinity, by the following mixture. At detector point $t$ use a centered circular Gaussian with covariance
$$
 \Gamma_{ab}(t)=\sum_{l\ne j,\ l\ge0}
      \rho_{jl}(t)\langle R_lx_a,R_lx_b\rangle .             \tag{3}
$$
Here and below the index zero is included in (3). One may weight both integrals by any scalar mask of modulus at most one independent of the array indices, with error uniform over these masks.

**Verification of (3).** For a fixed complex linear combination $x$ put $h_r=\Delta_r x$ and $\gamma_r(t)=\sum_{l\ne j,\ l\ge0}\rho_{jl}(t)\|R_lh_r\|^2$. Let $\mathbf E$ denote output integration followed by the ordered limits. With any bounded earlier-prefix multiplier $b$, including its dependence on $t$, we have
$$
 \mathbf E[bV_j h_r]=0,\qquad
 \mathbf E[b|V_jh_r|^2]=\mathbf E[b\gamma_r].
$$
Indeed for each fixed prefix the mask is fixed in the $i_r$ limit, so weak nullity and (1) give both equations. Prefix-dependent scalar squared norms differ from their ordered limits by zero in limiting mean absolute value. The coefficient for the residual profile is the difference between the total squared norm and the other projected squared norms. Orthogonality off the base makes this exactly the term indexed by zero.

We recall the estimate controlling the complex square. For $z,w$ in the difference space at level $r$ over $F_j$,
$$
 |\mathbf E[b(V_j z)(V_j w)]|
 \le (m+1)\|z\|\|w\|\,\mathbf E|b|.
$$
This follows by Cauchy–Schwarz and the preceding identity with $|b|$. For a fixed finite partition into prefix cells divide each indicator pairing by its limiting probability, discarding null cells. Each resulting bilinear form $D$ has norm at most $m+1$. The mean over $\zeta$ of $D(h_r,h_r)$ is zero by phase equivariance. Its local Lipschitz bound is $2(m+1)L\|h_r\|$ for seed Lipschitz bound $L$ of $x$. Spherical Poincaré applied to the two real components bounds its expected modulus by $C_m L(\mathbb E_\zeta\|h_r\|^2/M)^{1/2}$. The sphere inequality follows also by radial extension and real Gaussian Poincaré since the mean inverse squared Gaussian radius is $1/(2M-2)$ in real dimension $2M$.

Sum with cell probabilities. This controls the expected supremum over simple unit-disk masks on the partition. For fixed $N,r$ approximate the compact seed sphere by a finite net, quantize one nearly optimal test for each point and refine their partitions together. The bilinear bound controls the error uniformly as the net is refined. Thus the same bound holds for the full supremum over earlier-prefix masks. Summing over $r$ gives $O(\sqrt{N/M})$ by orthogonality.

Finally expand the characteristic exponential of the real part successively from the last index down. The linear term vanishes. In the quadratic term the complex square and its conjugate have just been controlled, leaving the factor $1-\gamma_r(t)/4$. Later factors are fixed detector masks of modulus at most one for large $N$. The Taylor remainders sum to $o(1)$, since for every fixed $\epsilon>0$ the sum of $\mathbf E[|V_jh_r|^2\mathbf1_{|V_jh_r|>\epsilon}]$ tends to zero by diffuseness, $\max_r\|h_r\|\to0$ and $\sum_r\|h_r\|^2=O(1)$ (take representatives bounded by twice each norm). The product of the factors approaches $\exp(-\sum_r\gamma_r(t)/4)$ uniformly. The variances add to (3) for the combination, by commutation with $\Delta_r$. This proves the assertion for characters. Cutoff on a large cube using bounded second moments and uniform trigonometric approximation give the test version.
**Using nonlinear rules.** One may also use fixed bounded measurable detector coefficients in a bounded Lipschitz rule, with uniform Lipschitz bound in the columns. For rules simple in $t$ this follows by the mask assertion. For a measurable family approximate on compact input balls by finitely many representatives in the uniform norm by equicontinuity, and truncate the tails. We will only need rules simple in $t$ at each fixed approximation.

As in [#3655, arrays §5](https://github.com/DTitovAI/physics-commons-research/blob/769dfb683932109e0469d3262c4f90f861ed584b/pc-90388-detector-masks/arrays.md), take incoming columns from the other labels $E_l$ with ordinary Gram matrix tending to identity in probability. Their limiting conditional law is independent complex Gaussians with variance $\rho_{jl}(t)$ for each column from label $l$, allowing zero variance. Consider a common-phase equivariant target function $\Phi$ of this tuple and $t$ with finite integrated second moment. Suppose it has conditional mean zero and is conditionally orthogonal to every incoming linear coordinate. Then it can be realized, to limiting $L^2$ accuracy, by a column in $E_j$ off the base.

Here are the details needed when some densities are zero. Approximate $\Phi$ in the joint model law by bounded Lipschitz rules simple in $t$, averaged over the common phase to preserve equivariance. Density follows first for rectangle functions and then by bounded continuous approximation in the finite-dimensional marginal law, using compact cutoffs and Lipschitz approximation. For one rule $\phi$ let $y$ be its pullback by the full unitary. Its base norm is $o(1)$ in probability by testing against unit base functions truncated at height $K$ (discarded cost $\|\phi\|_\infty/K$), the uniform mask conclusion and centered equivariance. Put $z=S_j(I-P_0)y$. This is another regular column for regular inputs, without any independence requirement. The pairing of the output rule with $U_jz$ equals $\|z\|^2$. Apply (3) including $z$ and truncate its last coordinate with the same first-moment tail estimate. Conditional Gaussian regression bounds the limiting comparison pairing by $\|z\|$ times the model distance of $\phi$ from $\Phi$. Indeed along any converging subsequence of the finitely many projected Gram data the incoming limiting marginal is the one above. The additional Gaussian coordinate is a linear combination of the incoming coordinates and an independent centered remainder at each $t$, even for singular covariance. The pairing with $\Phi$ vanishes and Cauchy–Schwarz handles the difference. The additional integrated variance is $\|z\|^2$ in the limit. This subsequence bound applies in probability by compactness of the bounded Gram data and continuity of the truncated comparisons. In particular the norm lost on projection can be made arbitrarily small. No lower bound on a nonzero eigenvalue has been used.

Project onto $E_j$ and off the base, clipping the pullback radially to a fixed Hilbert ball larger than the limiting target norm first. The clipping is inactive with probability tending to one at sufficiently small fixed approximation error. Use a slow diagonal of the approximations, taking thresholds so the first $k$ fixed norm and pairing comparisons hold to accuracy $1/k$ except on a set of seed probability at most $1/k$ before advancing. The resulting bounded columns are approximable in seed probability by regular arrays to arbitrary limiting accuracy. This class preserves (3) by the Lipschitz bound and continuity of Gaussian laws in their covariances. The argument for a fixed next rule therefore still applies, by approximation of its inputs first. Norms and pairings of finitely many realized functions at one detector converge to their joint model values by the same approximation. In particular later addition of incoming columns does not change earlier rules, which ignore them. This justifies using the rule any fixed finite number of times.

## 3. Balanced corrections with nonconstant intensities

We use the scalar equalizer of [#3574, §1](https://github.com/OpenRSI-Foundation/physics-commons/issues/3574), as in [#3655, §3](https://github.com/OpenRSI-Foundation/physics-commons/issues/3655). We recall the calculation. Set $s=m-1\le3$. Given a pair $a$ of common radius $A$, an independent pair $Z$ of standard circular Gaussians with second moment one, and an independent fair sign, choose $W$ such that $a+Z+W$ has equal moduli, and for each component
$$
 \mathbb E W_i=0,\qquad \mathbb E W_i\overline{Z_i}=0,\qquad
 \mathbb E|W_i|^2=1/s                                      \tag{4}
$$
conditionally on the past. The rule respects separate rotations of the two channels.

Rotate the old pair to radius $A$ on the positive ray, with rotated noises $g_i$. Try $X_i=r+g_i$ for $r\ge0$. Give $T_i$ the phase of $X_i$ and common radius $(|X_1|+|X_2|)/2$. Denote $L=\mathbb E|X_1|$, $u=\mathbb ET_1$, $J=\mathbb E|T_1|^2$, $B=\mathbb ET_1\overline g_1$, $V=J-u^2$. By independence and the sum of the two pairings with $X_i$ these are real and
$$
 u=(r+LL')/2,\quad J=(1+r^2+L^2)/2,\quad B=J-ru.
$$
Gaussian Poincaré gives $\operatorname{Var}|X_1|\le1/2$ and $L'\ge0$ by even convexity. Thus $2B-V=(r-u)^2+(1+L^2-r^2)/2\ge3/4$. Hence $B^2\le V\le2B-3/4\le4B^2/3$ and $1/2\le B\le3/2$. Choose the first hit $u/B=A$, possible measurably by continuity, the value zero at zero and $u/B\ge r/3$. Multiply $T_i$ by $(1+\eta c)/B$ for the fair sign $\eta$, choosing $c\ge0$ with $(1+c^2)J/B^2=A^2+1+1/s$, possible since $V/B^2\le4/3$. Rotate back and subtract $a+Z$. The first two moments and then the squared norm give (4). At $A=0$ the first hit is zero and the phase convention cancels almost surely.

**Initialization.** At each $j$ prepare a pair of starting columns $f_{0,j}$ and an auxiliary column $b_j$. For each of the three types take an orthonormal list $v_{r,l,h}$ of pullbacks at $j$ of normalized indicators of disjoint sets (also disjoint across types), $1\le r\le N$, $1\le l\le M$, $h\ge1$. Use
$$
 N^{-1/2}\sum_{r=1}^N\sum_{l=1}^M\zeta_l v_{r,l,i_r}.
$$
These unit columns are regular with base zero, seed Lipschitz constant one and replacement distances $\sqrt{2/N}$. At fixed $N$ their local supports have limiting measure zero. By diffuseness on $F_j$, projection there vanishes in the array space, so they belong to the lifted $E_j$. They are orthogonal locally to all bounded rules in the limit, and hence to all realized functions by approximation. Distinct labels are orthogonal off the base.

**Normalization at the detector.** At $j$ let $G_{q,l}$ be the incoming model pair for $f_{q,l}$, $l\ne j$, and $B_l$ the incoming auxiliary. At each $t$ put
$$
 D=\sum_{l\ne j}\rho_{jl}(t),\qquad
 Z_q=D^{-1/2}\sum_{l\ne j}G_{q,l},\qquad
 B_* = D^{-1/2}\sum_{l\ne j}B_l .
$$
These sums range over the other settings only. Where $D=0$ impose zero corrections. Else, conditionally on $t$, the normalized sums are independent standard circular Gaussian pairs and a standard scalar respectively, once the incoming Gram condition holds. The binary digits of $1-\exp(-|B_*|^2)$ supply independent signs. Starting with $a_0=0$, at round $q=1,\dots,R$ set
$$
 a_q=a_{q-1}+Z_{q-1}+W_q,\qquad
 \text{local target for }f_{q,j}=\sqrt D\,W_q .
$$

The new conditional squared norm in each channel is $D/s$, so the integrated squared norm is one. Equation (4) centers later corrections against earlier ones. Separate channel rotations give the cross-channel orthogonality and centering against the auxiliaries even with the auxiliary fixed. Regression of each fresh constituent on its sum and (4) give orthogonality to all fresh linear inputs. Past linear inputs use conditional centering, future ones independence. These assertions hold at each $t$ including zero sectors. The functions respect common phase. Thus §2 realizes the targets in the lifted $E_j$ for every fixed number of rounds. The Gram condition follows by induction using local pairings, the initial concentration and orthogonality across labels. No independence **between detectors** is assumed.

Sum all pairs $f_{q,j}$ for $0\le q\le R$, $1\le j\le m$ and divide by $\sqrt{m(R+1)}$. The Gram matrix tends to identity. In detector $j$, remove the initial local pair and the incoming round $R$ before division. The remaining model pair is $\sqrt D\,a_R$ with equal moduli. Thus its actual modulus difference tends to zero in probability by the joint comparison and approximation above. For fixed bounded rules the unbounded incoming linear terms may be truncated using diffuseness and bounded column norms. Letting the rule errors vanish then uses the modulus Lipschitz bound. The omitted terms have limiting norm per column one and $\sqrt s$. Thus with arbitrary positive slack all normalized distances are at most
$$
                \frac{2(1+\sqrt s)}{\sqrt{m(R+1)}} .
$$
Take $R$ large first, then $N$ large and a common successful seed. Finitely many norm and pairing inequalities with slack transfer through the ordered limits to actual vectors. Projections onto a prescribed finite-dimensional subspace are negligible off the base. Project them out and normalize by the inverse square root of the two-column Gram matrix, which tends to identity. This proves Theorem A.
## 4. Alternating reflections for Theorem B

Fix a length $L$ and then take $x$ from (2) so that on the support $D$ of $U_1x$ both $E_2$ and $E_3$ have restriction norms at 1 below $1/L$. Keep $x$ and the two reflections fixed for the following limit. In the specified region at 2 choose sets $B_n$ of positive measure tending to zero. Set
$$
 v_0=U_2^*(i\xi_2\mathbf1_{B_n}/\sqrt{\mu_2(B_n)}),
 \qquad v_1=T_3v_0,\quad v_2=T_2v_1,\quad v_3=T_3v_2,\ldots
$$
All columns have norm one and tend weakly to zero as $n\to\infty$. Also $T_2v_0=v_0$. Local diffuseness gives $\|(I-R_2)v_0\|+\|R_3 v_0\|\to0$ by duality. By (2) and weak nullity the odd columns approach $E_3$ and the even ones $E_2$, in norm distance, at every fixed step.

All distinct pairings tend to zero. First $v_0$ is asymptotically orthogonal to the odd columns. Applying $T_2$ gives the same for positive even columns. For completeness, simultaneous reflection of two positive indices can move them in opposite directions. If $0<a<b$, apply the reflection taking $v_a$ to $v_{a-1}$. It takes $v_b$ either to $v_{b-1}$ or $v_{b+1}$, preserving the absolute pairing and keeping the indices distinct. Iterate until the first index is zero. Extend the chain beyond $L$ when needed.

Let $v=L^{-1/2}\sum_{k=0}^{L-1}v_k$. Then $\|v\|\to1$ and $\langle x,v\rangle\to0$. Each reflection interchanges consecutive pairs along this chain, with $T_2$ fixing the start. At most one terminal term is left unmatched for each reflection, so
$$
 \|v-T_jv\|\le2/\sqrt L\quad(j=2,3),\qquad
 \|\mathbf1_D U_1v\|\le1/\sqrt L+o_n(1).
$$
For the inputs $(x\pm v)/\sqrt2$ the first distance is at most $\sqrt2\|\mathbf1_D U_1v\|$. At $j=2,3$ it is bounded by $\|v-T_jv\|/\sqrt2$. Indeed $(v+T_jv)/2$ is in pointwise phase quadrature with $x$ at that detector, giving equal moduli, and the replacement costs at most twice the norm change divided by $\sqrt2$. Orthogonalizing $v$ against $x$ and normalizing costs $o_n(1)$. First let $n$ grow at fixed $L$ and then take $L$ arbitrarily large. This proves Theorem B.

## 5. Why the new hypotheses matter

For use in both examples, a detector can carry a prescribed orthonormal basis of an incoming subspace to independent uniform circle coordinates $z_k$ on a standard product probability space, with an extra independent interval coordinate. The span is diffuse by the fourth moment bound $2\|v\|^4$. Its compression of each mask is scalar modulo a Hilbert–Schmidt operator by Bessel for the distinct off-diagonal characters $z_k\bar z_l$. The compression of $M_\gamma C$ is compact as a real operator for every fixed unimodular $\gamma$ by Bessel on $z_k z_l$ with multiplicity at most two. These statements hold also when restricted to a normalized detector sector, using the square-root normalization on that sector. Complete each isometry surjectively on the remaining infinite-dimensional summand. In the complement one can assign a specified infinite subsequence of a basis to normalized indicators of disjoint intervals in the independent coordinate, leaving infinite room for the other basis members. Call these vectors concentrated at this detector.

**Different profiles, including nonzero overlap.** Let $H=\bigoplus_{l=1}^4 A_l$ with each summand separable infinite-dimensional. At $j$ set $E_j=A_j$. Send basis vectors from each $A_l$, $l\ne j$, to distinct coordinates $z_k\sqrt{\rho_{jl}(t)}$ with $t$ the independent interval coordinate. Take bounded probability densities, for example at detector 1 take $1+\epsilon b(t)$ and $1-\epsilon b(t)$ on labels 2 and 3, where $b$ is $+1,-1$ on the two halves and $0<\epsilon\le1$. Take all other densities one. Complete with concentrated subsequences from each $A_j$ at its own detector. Bessel as above, with bounded weights grouped by the finitely many label pairs, proves (1), and the residual profile is immaterial.

No other compact-product decomposition can have the old common intensity property. Indeed any weakly null concentrated unit sequence at $l$ must approach that decomposition's exceptional space at $l$, by diffuseness of the complement. Compact products then put it asymptotically in the complementary space at 1 for $l=2,3$. The old condition would force the same limit against the half-interval mask for both subsequences. Their actual limits differ by $\epsilon$. This contradiction survives any common change of reference measure at 1.

**A triple outside every diffuse-complement compact-product decomposition.** Let
$$
 H=A_1\oplus A_2\oplus A_3\oplus D,\qquad D=K\oplus K,
$$
with infinite-dimensional separable summands. In $D$ put $C_2=K\oplus0$ and $C_3=\{(cu,\sqrt{1-c^2}u):u\in K\}$ with $c=1/4$.

* At 1 use the circle embedding on $A_2\oplus A_3\oplus D$ and complete on $A_1$.
* At $j=2,3$ use two disjoint half-detectors. On the first, embed the two other $A_l$ by the circle construction and complete on $A_j$. On the second, embed $D\ominus C_j$ by the circle construction and complete on $C_j$. In the latter completions arrange concentrated subsequences corresponding to the same orthonormal subsequence $u_n$ of $K$ in the two parametrizations of $C_j$.

For Theorem B take $E_j=A_j\oplus D$, $j=2,3$. Both are diffuse at 1. The first half at 2 gives precisely the two local diffuseness requirements. Each reflection preserves $D$, and on the first half the compact conjugation compression above gives (2) for every fixed pair of phases. The two subspaces have infinite-dimensional intersection. Any alternative compact-product decomposition with diffuse complements would have to absorb the two concentrated sequences into the respective exceptional spaces. Their mutual inner products are $1/4$ for every $n$, contradicting compact products and weak nullity. This excludes Theorem A and the earlier common-profile and Gaussian hypotheses for this triple.

**Comparison with two further tests.** In both examples use smaller spaces $G_j=A_j$ for the quartet and $G_1=A_1$, $G_j=A_j\oplus C_j$ for the triple. Write $P_j'$ for their projections. The complements are diffuse at their own detectors and have compact conjugation compressions for all fixed phases by the same Bessel argument. For distinct indices $\|P_i'P_j'\|\le1/4$, so a unit sequence cannot concentrate at two detectors. This excludes the concentration split of [the proposal, Proposition C](https://github.com/OpenRSI-Foundation/physics-commons/issues/3386). Further $\sum_j P_j'\le(5/4)I$ by the two-by-two matrix on $D$ (and the bound is one for the quartet). If weakly null unit sequences $u_n,v_n$ obeyed $U_j^*M_{\gamma_j}CU_jv_n=\lambda_j u_n+o(1)$ for fixed unimodular masks and constants, compact compression would give
$$
 \|(I-P_j')u_n\|\le\|P_j'v_n\|+o(1).
$$
Summing squares yields $m\le 5/2+o(1)$. This excludes the sufficient character test of [#3577, Theorem 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/3577), since such a character puts zero in the essential spectrum of the sum of squared defects, giving these sequences by spectral projections with $v_n$ the common conjugate of $u_n$. The argument concerns that specific test. The tangent estimate of the same work is used positively in §4.

Neither (1) nor (2) has been established for arbitrary unitaries. In particular surjectivity alone supplies neither conditional covariance control nor a chain of the required escaping reflections.

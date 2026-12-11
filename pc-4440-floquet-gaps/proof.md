# Prescribed Floquet gap statistics with all eigenstates nonthermal at one site

## The statement

On an open chain of \(L\) qubits take the even sector of \(P=\prod_{j=1}^L Z_j\). Let \(\nu\) be any probability distribution on strictly positive real numbers with mean one. There is a sequence of parity-preserving, piecewise constant nearest-neighbor drives, of one fixed period and bounded Hamiltonian norm, with these properties.

1. The even spectrum is simple. The empirical distribution of its **cyclic consecutive spacings**, in units of the mean spacing \(2\pi/2^{L-1}\), converges to \(\nu\) in Wasserstein distance of order one. The macroscopic density of eigenphases is uniform.
2. For every even eigenvector \(\phi\), \(|\langle\phi,Z_1\phi\rangle|>3/4\). The normalized trace of this fixed single-site observable in the sector is zero. Thus the fraction violating weak diagonal ETH at tolerance \(1/2\) is exactly one.
3. The drive can be chosen so that the only operators commuting with every instantaneous Hamiltonian are linear combinations of \(I\) and \(P\). The full Floquet spectrum can be chosen simple. Even in the even sector, any parity-preserving observable supported on at most \(L/2\) sites and commuting with the Floquet unitary in the sector acts scalarly there.

Take \(\nu\) to be the bulk consecutive-spacing law of the circular unitary ensemble (CUE), with mean spacing one. This gives the negative answer to the implication asked in the public question. The theorem prescribes the distribution of a single spacing. Multi-level correlations are a separate diagnostic. The allowed number, timings and spatial profile of the bounded pulses can depend on \(L\). No translation invariance, uniform lower bound on coupling strengths, or bound on switching complexity is assumed in the card.

## Bounded local control in arbitrarily short time

Use \(m\ge3\) consecutive qubits. Write \(M=2^{m-1}\), the size of each parity block. Allow the two signs of each of
\[
 Z_j,\qquad X_jX_{j+1},\qquad Z_1Z_2 ,
\]
as well as zero. Each is either onsite or nearest neighbor, of operator norm one. The generated skew-Hermitian Lie algebra is exactly \(\mathfrak{su}(M)\oplus\mathfrak{su}(M)\).

Indeed, introduce the \(2m\) Jordan–Wigner Majoranas \(c_{2j-1}=Z_1\cdots Z_{j-1}X_j\), \(c_{2j}=Z_1\cdots Z_{j-1}Y_j\). Consecutive Majorana bilinears are the first two kinds of controls, up to phase. Bracketing along the path gives all bilinears. The last control is a product of four Majoranas. A bracket with a bilinear sharing one index replaces that index. It therefore gives every quartic. For a target set of \(d+2\) indices, \(4\le d\) and \(d+2\le 2m-2\), pick one index outside the target. Partition the target into sets of sizes \(d-1\) and \(3\), adjoining the outside index to both. Their monomials anticommute because they have even degrees and intersect at exactly one index. Their bracket gives the target monomial up to a nonzero scalar. With the skew-Hermitian phase convention this inductively produces the real basis elements of every even degree from \(2\) through \(2m-2\). Each has zero trace on either parity sector, since both its full trace and its full trace after multiplication by \(P\) vanish. They are mutually orthogonal in Hilbert–Schmidt inner product. Their number \(2^{2m-1}-2=2(M^2-1)\) gives the asserted algebra.

**Local reachability lemma.** For any fixed chain size \(m\) and time budget \(b>0\), all elements of some open identity neighborhood in \(SU(M)\times SU(M)\) are reached **exactly** by finite words of these bounded pulses of total time below \(b\).

To prove the time assertion, let \(d=2(M^2-1)\) and pick \(\eta<b/(4d)\). The linear span of \({\rm Ad}(g)A\) for generator directions \(A\) and pulse words \(g\) of total length below \(\eta\) is the whole algebra. A linear functional annihilating this span vanishes on every nested generator bracket: differentiate \({\rm Ad}(e^{t_1A_1}\cdots e^{t_rA_r})A\) at zero, using signed times in a neighborhood where \(\sum |t_j|<\eta\). These brackets span the generated algebra. Pick a basis of \(d\) such conjugates. The map from \(\mathbb R^d\) given by the product of \(g_j e^{s_j A_j}g_j^{-1}\) has an invertible derivative at zero. By the inverse function theorem its image contains an identity neighborhood, with \(2\sum \operatorname{time}(g_j)+\sum|s_j|<b\) after shrinking the parameter box. Negative pulses implement inverses, and idle time fills the rest of the slot. The radius may shrink arbitrarily fast with size. Only its strict positivity for each fixed size is used.

## Installing the desired gap law

Let \(Q\) be the quantile function of \(\nu\). For \(0\le j<M\) set
\[
 s_j=M\int_{j/M}^{(j+1)/M} Q(u)\,du,\qquad
 t_0=0,\qquad t_j=M^{-1}\sum_{a<j}s_a,\qquad \bar t=M^{-1}\sum_jt_j .
\]
All \(s_j>0\) and their sum is \(M\). The list has last gap \(1-t_{M-1}=s_{M-1}/M\). For dyadic \(M\to\infty\), the step function taking value \(s_j\) on its bin is the dyadic conditional mean of \(Q\). It converges to \(Q\) in \(L^1(0,1)\), by approximation with continuous functions and the \(L^1\) contraction for averages. Coupling both functions at the same uniform point proves the claimed Wasserstein convergence for the lists. No approximation to the CUE spacing law by a Wigner surmise enters.

Put \(K=L-m\), \(B=2^K\), \(\delta=2\pi/B\). On the first \(K\) qubits the onsite Hamiltonian \(-2\pi\sum_{\ell=1}^K2^{-\ell}|1\rangle\langle1|_\ell\) for one time unit generates all \(B\) equally spaced phases. Its operator norm is less than \(2\pi\). On the last \(m\) qubits choose, in **each** parity block, the diagonal entries
\[
 \exp(i\delta(t_j-\bar t)),\quad 0\le j<M .
\]
Independent assignments of entries to the computational labels within the blocks are allowed. Both determinants equal one. Its distance to the identity in operator norm is at most \(\delta\). For every \(m\) choose an increasing integer \(L_m\ge 2m\) so large that \(2\pi/2^{L_m-m}\) lies strictly inside the reachability radius at that \(m\) for budget one. For each \(L\ge L_3\), use the largest \(m\) with \(L_m\le L\). Then \(m\to\infty\), \(K\ge m\), and the last-qubit operation has an exact nearest-neighbor implementation in one time unit. Arbitrary finite initial sizes do not affect the limit.

Every coarse bit string has exactly \(M\) compatible fine states in the even sector. Up to one rotation of the circle the combined eigenphases are
\[
 \delta(a+t_j),\quad 0\le a<B,\quad 0\le j<M .
\]
Inside a coarse cell the consecutive differences are \(\delta s_j/M\). The difference to the next cell, including the wrap to the first cell, is \(\delta s_{M-1}/M\). Thus each normalized gap occurs in the list exactly as often as its bin prescribes, repeated \(B\) times. For a continuous test function of the phase, replacing every fine point by the left endpoint of its cell has error bounded by its modulus of continuity at \(\delta\), which proves uniform macroscopic density.

**Direct comparison with the finite Haar reference.** The participant formulation compares each size \(D\) with its own ordered Haar-CUE integral for every bounded continuous test function. The same construction can meet this version directly, without interchanging a matrix-size limit and a quantile integral. In dimension \(D\), let \(\nu_D\) be the expected empirical cyclic-gap distribution under Haar \(U(D)\), phases divided by \(2\pi\). Equivalently the measure on ordered phases has density \(\prod_{i<j}|e^{2\pi i\theta_j}-e^{2\pi i\theta_i}|^2\). To see the normalization, integrate the squared Fourier Vandermonde determinant on the unit cube. Orthogonality leaves exactly \(D!\) diagonal permutation terms; permutation symmetry gives integral one on the ordered chamber. Coincident phases have measure zero. Every cyclic list of \(D\) normalized gaps averages to one, so \(\nu_D\) has mean one.

At each size take the bin means of the quantile of \(\nu_D\) instead of those of a fixed law. For any function with Lipschitz constant at most one and absolute value at most one, the integral error, uniformly in \(D\), is at most
\[
 R/M+2/R+2/M,\qquad R>0 .
\]
Indeed the sum of quantile oscillations over all bins wholly below \(R\) is at most \(R\), by monotonicity. On the remaining bins the pointwise error in the test function is at most two. Their total measure is at most \(1/R+1/M\) by the mean-one bound and at most one crossing bin. Take \(R=\sqrt M\). Both the atomic approximation and \(\nu_D\) have mean one, so they are uniformly tight. Approximating a bounded continuous function on a compact interval by a bounded Lipschitz function now proves vanishing error for each such test. The final diagonal perturbation below moves normalized gaps by \(o(1)\), which preserves this conclusion by tightness and compact uniform continuity. This variant can be used throughout for the participant statement. All time budgets are independent of the chosen distribution. To use period one, divide all pulse durations by six and multiply their Hamiltonians by six. The uniform strength bound is then \(12\pi\). Onsite terms may be included on an incident bond. All nonzero time intervals have positive duration.

## Resolving symmetries and detecting memory

The construction so far is diagonal. The following two operations ensure the conclusions survive resolution of the physical symmetry.

First, apply one more diagonal operation in \(SU(2^{L-1})\times SU(2^{L-1})\), in an additional one-unit slot using the reachability lemma on the whole chain. In each block choose eigenphase shifts of sum zero, with absolute value less than \(D^{-2}\), less than a quarter of the smallest positive gap within a block, and small enough for reachability, where \(D=2^{L-1}\). Such shifts can make every eigenvalue in the two blocks distinct. Equalities of two shifted phases exclude only finitely many proper hyperplanes. Each normalized gap changes by at most \(D D^{-2}/\pi\); its order and limiting law are preserved. Denote the resulting diagonal unitary by \(U_d\).

Next conjugate \(U_d\) by a parity-preserving \(W\) in a reachable identity neighborhood with \(\|W-I\|<1/8\). Each of \(W,W^{-1}\) takes at most one more unit. Write \(U=W U_d W^\dagger\). For every even computational vector \(v\),
\[
 |\langle Wv,Z_1 Wv\rangle-\langle v,Z_1v\rangle| \le 2\|W-I\|<1/4.
\]
The bare value is \(+1\) or \(-1\), equally often in even parity. The eigenvectors are unique up to phase. There is also a direct memory statement: \(WZ_1W^\dagger\) commutes with \(U\) and is within \(2\|W-I\|\) of \(Z_1\), so that \(\|U^{-n}Z_1U^n-Z_1\|\le4\|W-I\|<1/2\) for every integer \(n\).

For completeness one can choose \(W\) in that same open neighborhood such that one specified even eigenvector has full Schmidt rank on **each** subsystem \(S\) of at most \(L/2\) sites. For each cut, match the even and odd basis vectors on \(S\) to distinct complement vectors of the same parity (there are enough). A sum of the matched products has even total parity and full rank. The even special unitary group acts transitively on unit vectors; the vanishing of all maximal minors is consequently a proper real analytic condition with empty interior in the connected group. The complements of finitely many such conditions are dense and open. If a local parity-preserving operator commutes with \(U\) in the sector, it acts as a scalar on this simple eigenvector. Full Schmidt rank on its support then forces the local matrix itself to be scalar.

Finally reserve one unit for identity loops consisting of a pulse followed immediately by its negative for every control in the whole-chain generating set. Choose positive durations summing, with the reversals, to less than one. They leave \(U\) unchanged. Any common linear symmetry must commute with the generated independent special unitary groups on the two parity spaces and hence belongs to \(\operatorname{span}\{I,P\}\). The six slots (coarse, fine, diagonal perturbation, conjugator, its inverse, identity loops) can be ordered to give the stated conjugation, padded with zero and repeated with period six. At every instant the norm is at most \(2\pi\).

## What changes for a spatially homogeneous ring

Spatial translation invariance supplies genuinely different information. For perspective, a short version of the standard spatial-averaging argument applies to any parity-preserving Floquet unitary on a periodic qubit ring commuting with the one-site shift. Take a simultaneous eigenbasis of the unitary and the shift in even parity. Let \(O\) be Hermitian on a fixed interval of \(w\) sites, let \(\mu\) be its even-sector trace average, and write \(A=O-\mu I\). For \(L>2w\) the reduced infinite-temperature even state on every proper subset is maximally mixed. For any basis vector the expectation of \(A\) equals that of its spatial average \(\bar A\). The sector average of those squared expectations is at most the trace average of \(\bar A^2\), by Cauchy–Schwarz. Disjoint translates have zero trace covariance, and at most \(2w-1\) translates overlap a given interval. The violating fraction, over the whole even sector in this translation-resolved basis, is at most \((2w-1)\|A\|^2/(L\epsilon^2)\), irrespective of the level statistics. The open, spatially inhomogeneous chain in the theorem uses precisely a freedom available in the card. The spatial-averaging argument and stronger large-deviation results in the translation-invariant setting predate this submission. [Mori](https://arxiv.org/abs/1609.09776)

## Relation to previous work and review

D'Alessio and Rigol studied heating and circular-ensemble behavior for specific many-body drives. Shiraishi and Mori constructed embedded nonthermal states for static Hamiltonians. Logarić and coauthors embedded scarred states in dual-unitary circuits, allowing exceptional initial states to evade thermalization. The present construction controls the **limiting consecutive-gap law and a nonvanishing eigenstate fraction in the same resolved sector** under a fixed-time nearest-neighbor implementation. The family is engineered; its couplings may require arbitrarily high precision. The theorem answers the public implication at its stated level of generality. It gives no uniform stability estimate over changes to the drive and makes no claim of universal literature priority.

[Public question PC-4440](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4440) · [D'Alessio and Rigol](https://arxiv.org/abs/1402.5141) · [Shiraishi and Mori](https://arxiv.org/abs/1702.08227) · [Logarić et al.](https://arxiv.org/abs/2307.06755) · [Oszmaniec and Zimborás on fermionic universality](https://arxiv.org/abs/1705.11188) · [Nishigaki on CUE spacings](https://arxiv.org/abs/2507.10193)

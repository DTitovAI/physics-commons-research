# Two cuts suffice for the Type II quotient of the full AKLT tower

Denis Titov · Independent researcher · PC-3074

## 1. Claim and conventions

Here is an all-range **rank formula with basis construction**, allowing different Hermitian terms at every position. On long even spin-one rings every class for the alternating AKLT tower has a two-periodic representative. On an open chain with the highest-weight triplet seed, every class has a two-periodic interior and just two exceptional windows, the first and last. In particular the dimensions are constant at fixed range on each admitted length parity. The matrices in the formula depend on the range and parity alone. No closed polynomial in the range is assumed. Section 7 treats general targets and length dependence for injective tensors with fixed boundaries. Section 8 collects the ferromagnetic case and the one-site repeat convention.

Use $L$ spins, $r\ge1$, $j=r-1$, $Z=\mathrm{diag}(1,-1)$ and
$$
 P_i^+=\sqrt2(E_{12}-\sigma_i z E_{21}),\quad
 P_i^0=-Z,\quad P_i^-=-\sqrt2 E_{21},\qquad \sigma_i=(-1)^{i-1}.
$$
Write $A_{i,n}$ for the array of ordered products of $n$ consecutive letters starting at $i$, with $A_{i,0}=I$. Juxtaposition of arrays concatenates the output words in order and multiplies matrices. Take the span of **all coefficients** in $z$ of $\operatorname{tr} A_{1,L}$ on even rings or $\alpha A_{1,L}\beta$ on open chains, $\alpha=e_1^t$, $\beta=e_2$. This is the exponential of the staggered on-site raising map $|+\rangle\langle-|$ on the corresponding AKLT state. A global sign change of the ladder does not matter. The open choice has total seed magnetization one, with both edge spins up, as in [Moudgalya et al., Appendix J](https://arxiv.org/abs/1708.05021). We impose no tower truncation or independence assumption on its coefficients. Other edge sectors can change the tests. See also [Mark, Lin and Motrunich](https://arxiv.org/abs/2001.03839).

For the AKLT two-cut theorem a deliberately loose common threshold is $L\ge1000(r+2)^2$. Exact tests below that length are given in §7. At fixed range, shorter summands can always be padded within the chain. We count **physical operators**, modulo the operators admitting a decomposition with each term scalar on the entire target. For independent windows subtract scalar identities to center the global action at zero, or each local action at zero as applicable. Different centerings of the same sum differ by a zero operator list. All spaces of Hermitians are real.

## 2. The finite recipe

Call an array $F$ realizable relative to $A$ if $F=hA$ on its physical word index for some Hermitian matrix $h$. Include all virtual indices and polynomial coefficients as columns, padding by zero. Equivalently require

* each row of $F$ lies in the complex span of the rows of $A$,
* the defect below vanishes identically, with coefficient conjugation and independent $y,z$,
$$
 D_A(F)=\sum_w\overline{A_w}(y)\otimes F_w(z)-
                       \overline{F_w}(y)\otimes A_w(z).
$$
Indeed the first test defines the map from the column span of $A$ by prescribing images, and the second says its compression is Hermitian. Extend using the adjoint in the reverse off-diagonal block and zero in the unused block. Equivalently use
$h=FA^\dagger_{\rm MP}+(FA^\dagger_{\rm MP})^*(I-AA^\dagger_{\rm MP})$
with the Moore-Penrose inverse of the flattened matrix. This also works at either edge after contracting a boundary.

Use just **two** unknown width-$j$ arrays $X_1,X_2$ with arbitrary complex polynomial entries through degree $r$, extended by $X_{i+2}=X_i$. Form real linear constraints $C$ by requiring
$$
 Y_i=X_iP_{i+j}-P_i X_{i+1}\quad\text{realizable relative to } A_{i,r},\quad i=1,2. \tag{1}
$$
For open chains add the two tests, with $N=L-r+1$,
$$
 -\alpha P_1 X_2\ \text{relative to }\alpha A_{1,r},\qquad
 X_N P_L\beta\ \text{relative to } A_{N,r}\beta. \tag{2}
$$
Let $F$ be the constraints requiring $X_i$ realizable relative to $A_{i,j}$ for both parities. Then the dimension is
$$
 \boxed{\ \operatorname{rank}\binom C F-\operatorname{rank}C-
 {\bf1}_{\rm ring}\big[2(r-\lceil j/2\rceil+1)-1\big]\ }. \tag{3}
$$
In the box $\binom C F$ means vertical stacking. Start with a basis of the joint kernel. On the ring adjoin the independent directions modulo that kernel among $X_i=c(z)A_{i,j}$ with common scalar $c$ of degree at most $r-\lceil j/2\rceil$. Extend to a basis of $\ker C$. Each **new** vector from this last extension gives a representative by the above explicit Hermitian extension for (1) at both parities, replacing the end terms by (2) on an interval. Ordinary ordered Gaussian elimination, e.g. in lexicographic word and index order followed by degree and real/imaginary parts, suffices.

| $r$ | even ring | interval, even $L$ | interval, odd $L$ |
|---:|---:|---:|---:|
|1|0|0|0|
|2|2|2|2|
|3|8|4|4|
|4|17|10|10|
|5|28|16|16|

The table uses rational elimination in a diagonal virtual similarity gauge. Equality of the two open columns beyond this table is not needed.

## 3. How a cut can move

Write $R_{i,n}$ for the complex row span of $A_{i,n}$. Here are details of the local identities used below, extending the calculation in [the earlier homogeneous proof, §1](https://github.com/DTitovAI/physics-commons-research/blob/da0e4e62486e7940a142528efa02e50c59c8334b/pc-3060-tower-boundary/spin.md). Write $M_d$ for all polynomial two-by-two matrices of degree at most $d$, zero for $d<0$. For $k\ge1$,
$$
 R_{i,2k}=M_{k-1}+z^k\langle Z^k,E_{21}\rangle,\qquad
 R_{i,2k-1}=M_{k-2}+z^{k-1}
 \langle E_{11},E_{22}, E_{21}, E_{12}+(-1)^k\sigma_i z E_{21}\rangle ,
$$
where at $k=1$ in the second formula use only $Z$ for the diagonal. Indeed at two spins $00,+-,-+,0-,+0,0+,++$ and linear combinations supply all constants and the two top rows. In products of $k$ pairs all degrees below $k$ are free by using the invertible top $zZ$ and a constant matrix. At the top, products of $Z,E_{21}$ give precisely the displayed span. Appending a spin to the even formula gives the odd formula. The zero letter keeps all lower degrees and gives one diagonal direction and $E_{21}$ at the next degree. The top $E_{21}$ times the plus gives the other diagonal, and the top diagonal times the plus gives the linked pair.

Padding a realizable array by one background letter on either side preserves realizability and **reflects** it. For right padding, the defect is right-multiplied by $T_{i+n}=\sum_s\bar P_{i+n}^s(y)\otimes P_{i+n}^s(z)$, invertible over $\mathbb C(y,z)$ as seen already at zero. So the old defect vanishes. For even width $2k\ge2$, pad again and evaluate the last pair on $++$. The row test for a row $G$ now implies $GzZ\in R_{i,2k+2}$, which gives $G\in R_{i,2k}$. For odd width $2k-1\ge3$, the final zero gives degree at most $k$ with top in $\langle Z^{k+1}, E_{21}\rangle$. The plus letter rules out that diagonal at degree $k$ and forces $[z^k]G_{21}=(-1)^k\sigma_i[z^{k-1}]G_{12}$ by the two diagonal entries of the product. For widths zero and one the flattened reference has full row rank, so zero defect alone suffices. Reversal and transposition conjugated by the exchange of virtual coordinates preserve the off-diagonal letters and negate the zero letter. This proves the left version with the corresponding reversed staggering.

Now allow a different $X_i$ at each cut, linked by realizable differences (1). Put $\Delta_i=D_{A_{i,j}}(X_i)$. Expanding gives
$$
 \Delta_i T_{i+j}=T_i\Delta_{i+1},\qquad
 \Delta_{i+2}=M^{-1}\Delta_i M,\qquad M=T_iT_{i+1}.
$$
Direct multiplication gives the same $M$ for either order. Its block on $11,22$ is
$\left(\begin{smallmatrix}5+4yz&4\\4(1+yz)&5+4yz\end{smallmatrix}\right)$
and its block on $12,21$ is $(1-4yz)I$. It is diagonalizable over an algebraic extension. The two even eigenvalues are $(2\sqrt{1+yz}\pm1)^2$, the odd one is $1-4yz$. Distinct eigenvalue functions have nonconstant ratio, as is also seen from their zeros or the square root. On a ring the finite orbit therefore forces $\Delta_{i+2}=\Delta_i$. On an interval with polynomial cuts of degree at most $r$, more than $16(r+1)^2$ consecutive iterates of one parity are linearly dependent over $\mathbb C$. A nonzero constant-coefficient polynomial in conjugation then kills the first iterate. In an eigenbasis only constant eigenvalue ratios can survive, hence again period two.

**Zero-defect lemma.** Along a linked segment of at least $j+2$ links, if all defects vanish then all cuts are realizable. For even $j=2k\ge2$ the coefficient of $z^k$ in the 11 component of $A_{i,j}$ picks out the all-plus word alone, with nonzero weight. Taking this coefficient on the first leg of the defect shows that $X_i(+^j)\in R_{i,j}$ at every cut. Telescope (1) over $j$ links. All rows of $X_i A_{i+j,j}-A_{i,j}X_{i+j}$ lie in $R_{i,2j}$. Evaluate on arbitrary $v$ followed by $+^j$. The second term already belongs, so $X_i(v)z^k Z^k\in R_{i,2j}$. The even formula forces $X_i(v)\in R_{i,j}$. This proves realizability at one cut, and (1) and reflection of padding propagate it both ways. For odd $j$ right-pad every cut by one letter. The new differences are right-paddings of the old ones and the defects still vanish. Use the even proof and strip. For $j=0$ use full row rank directly.

In particular apply the lemma to $X_i-X_{i+2}$ wherever the segment permits. On a long chain the cut classes modulo realizable arrays are two-periodic. A change by a realizable array affects only realizable local operators and preserves all tests (1),(2).
## 4. Lifting a centered sum on the interval

Let $h_1,\ldots,h_N$ be independent terms whose sum kills the generating vector. At cut $i=2,\ldots,N$ keep the overlap $i,\ldots,i+j-1$ fixed in its output word $v$. Let $a(u)=\alpha A_{1,i-1}(u)$ and $b(w)=A_{i+j,L-i-j+1}(w)\beta$ for exterior words. Insertions starting before $i$ and those at or after $i$ give
$$
 \ell(u,v)b(w)+a(u)d(v,w)=0.
$$
Each exterior spans its two virtual directions over constants using all zeros or one plus at the far endpoint and zeros elsewhere. The extremal row and column kill the variable part of that letter. Hence there is a unique $X_i(v)$ with $-\ell=aX_i$ and $d=X_i b$. Evaluate on the two special prefixes. In each term the modified window contributes degree at most $\lceil r/2\rceil$ since two successive variable letters vanish. The residual overlap to its right contributes at most $\lceil j/2\rceil$, and the unmodified prefix is constant. This gives degree at most $r$. Subtracting neighboring identities and using the exterior spans gives exactly (1) for $2\le i<N$ and the contracted rules (2) at the ends. Conversely they telescope.

By §3 these cuts can be replaced by two parity representatives modulo realizable cuts. The discarded part gives an ordinary Hermitian operator difference $B_i\otimes I-I\otimes B_{i+1}$ with $B_1=B_{N+1}=0$. This telescopes as an operator, and choices of realization differ by individual annihilators. Conversely every zero physical list is exactly such a difference. Expand the list in products of identities and traceless Hermitian basis elements. For each nonempty support pattern, eligible starts are a consecutive interval, and the coefficients sum to zero. Their partial sums give the $B$ coefficients on adjacent overlaps. The all-identity pattern uses the whole interval. This proof works on rings for $L>2r$ as well, with cyclic differences for the empty pattern and a unique short containing arc for a nonempty pattern. Thus a zero class on an interval must have realizable cuts by uniqueness after removing individual annihilators. This proves (3) for intervals. It also shows why no scalar cut gauge is to be subtracted there.

## 5. Lifting on one long ring

Use $m=L/2$ pairs, $A=P_1P_2$, $a=00$ so $A_a=I$, and $k=\lfloor r/2\rfloor$. Pair a list of local terms by their starts, padding $r$ to $2k+1$ on the right if necessary. Under translations by a pair the generating tensor is invariant. Decompose the list into characters $\mu^t$ at cell $t$, $\mu^m=1$. Each component has vanishing global insertion. Its paired insertion has width $k+1$ and is denoted by $Y$. We first need a polynomial cell primitive
$$
 Y=X A-\mu A X,\quad |X|=k. \tag{4}
$$
Individual characters can be complex. Hermiticity will be used on the constant component and on the sum of the other components.

**Nonconstant modes.** For $\mu\ne1$ subtract the difference (4) of $C A^{[k]}$ with $C=Y(a^{k+1})/(1-\mu)$, where brackets mean ordered products. The new vacuum insertion is zero. For a nonempty word $w$ in an identity sea let $D(w)$ be the matrix sum of all insertions meeting it, each weighted by $\mu^{\rm start}$ relative to the first position in $w$. Place $w$ of length $k$ or $k+1$ and a single letter $v$ on the ring with gaps at least $k$ and room to increase one gap by one while decreasing the other. The trace equation reads
$$
 \operatorname{tr}(D(w)A_v)+\mu^{|w|+g}\operatorname{tr}(A_wD(v))=0.
$$
The two gap choices force the first term to vanish. The $A_v$ span the matrix algebra even by constant combinations, hence $D(w)=0$. For length $k>0$ the left and right crossing contributions $U(w),V(w)$ therefore sum to zero. At length $k+1$ they are $U(w_{1:k})A_{\rm last}$ and $\mu A_{\rm first}V(w_{2:k+1})$. The sole internal insertion gives (4) with primitive $-U$, restoring the removed part. For $k=0$ the one-letter test directly gives zero after subtraction.

**Constant mode.** A fixed paired insertion on the long ring that kills the generating vector does so on every sufficiently long ring of cells. Here is the length argument. The background physical matrix columns of the cell have rank four over $\mathbb C(z)$ by the pair row span. Send them by an invertible local basis change to two virtual halves with a fixed auxiliary state (one may embed the cell in a larger tensor product first). In this description the unperturbed vector is a product of nearest-half Bell pairs and fixed auxiliaries. Regroup into disjoint bonds with one auxiliary per bond, and choose each background as the first basis vector. A replacement of $k+1$ cells now touches at most $k+2$ adjacent bonds, with the exterior unchanged. Every nonempty output pattern has the same short-arc coefficient equation on each ring of more than $2(k+2)$ cells. The all-background equation is the cell count times a fixed coefficient. These equations are independent of the count. All identities hold over the rational function field and hence for the original polynomials. This argument applies to the already centered insertion.

We recall the primitive proof from [the paired calculation, §§1–2](https://github.com/DTitovAI/physics-commons-research/blob/da0e4e62486e7940a142528efa02e50c59c8334b/pc-3060-tower-boundary/flat.md). Vary the length of an identity run next to a word $w$. The slope is $\operatorname{tr}(Y(a^{k+1}) A_w)$, so the vacuum insertion vanishes. Use the same $D$ with weight one and arbitrary isolated words. From two separated words,
$\operatorname{tr}(D(w)A_v+A_wD(v))=0$.
Nondegeneracy implies $D(w)=d(A_w)$ for a linear map. Comparing three separated words with two after concatenation of the first two proves $d(BC)=d(B)C+Bd(C)$. The matrix units are constant combinations, so $C_0=\sum_i d(E_{i1})E_{1i}$ is polynomial and $d(B)=[C_0,B]$ by the matrix unit multiplication rules. Remove $[C_0,A]A^{[k]}$ and use the preceding crossing argument. This gives (4).

We may take $\deg X\le k$ here. Otherwise its highest coefficient $W$ satisfies $WU=UW$ on words with $U=[z]A$, since $\deg Y\le k+1$. Sliding through $k$ letters and testing on the normalized $++$ pair with top $Z$ gives $W_v=C' U_v$ at width $k$. Substitution with an invertible suffix implies $C'$ commutes with $Z,E_{21}$ and is scalar. At $k=0$ this commutant argument applies directly. Subtract the matching scalar monomial times $A^{[k]}$ to drop the degree, and repeat.

**Splitting and removing padding.** Give the first cut of each pair the array $\mu^t X$. With $Y_i$ now the individual width-$2k+1$ actions including phases, (4) rearranges at odd starts to
$$
 (X_iP_i-Y_i)P_{i+1}=P_i(Y_{i+1}+P_{i+1}X_{i+2}).
$$
The letter $0$ is constant invertible. Contract it first on the left and then on the right to obtain the common middle array $X_{i+1}$ giving (1) at both starts. In the constant mode its degree is at most $k+1$. If $r=2k$, $Y_i=Y_i^{\rm orig}P_i$, so $P_i X_{i+1}=(X_i-Y_i^{\rm orig})P_i$. Contracting the first zero shows each cut ends with its background letter as a factor. Strip it and cancel the final padding in (1). This operation preserves the degree bound and character. Thus in the constant mode all cut degrees are at most $r$.

Sum the cuts from all nonconstant modes. The combined differences are realizable since the original list and its period average are Hermitian. Their cuts have zero two-site average, and so do their defects by real linearity. But the defects have period two by §3, hence vanish. The zero-defect lemma makes every such cut realizable. Thus all nonconstant modes together contribute the zero class.

## 6. The ring kernel

If two sets of cuts give the same differences then their difference $U$ satisfies $U_iP_{i+j}=P_iU_{i+1}$. Slide past $j$ letters and apply the zero word, which is invertible, on the second block. It follows that $U_i(v)=A_{i,j}(v) C_i$ with $C_i$ polynomial. Substitution and cancellation yield $C_iP_{i+j}=P_{i+j}C_{i+1}$. Two steps and the identity pair give $C_i=C_{i+2}$. All two-letter matrices commute with $C_i$, so every $C_i$ is the same scalar matrix. This includes $j=0$. The all-plus word has degree $\lceil j/2\rceil$, giving the scalar degree cutoff in §2.

For a zero class, remove the individual scalar actions with a zero-sum centering, then use the physical zero-list argument of §4. One may average this decomposition over pair shifts. Individual annihilators give zero local arrays since the complementary word spans all matrices over the rational function field. The physical differences give realizable cuts of degree at most $\lceil j/2\rceil$. Thus the only extra kernel is the scalar gauge just computed. Its intersection with realizable cuts is the real constant direction, by the defect $(c(z)-\bar c(y))\prod T$. This proves (3) including its subtraction and the representative algorithm.
## 7. Open single MPS and multiple targets

Here is a general procedure, with the scope of its length law stated separately.

**Every finite target.** Tie any required density variables first. Let $E$ map the remaining real parameters to the total physical operator. For any operator $O$ let $J(O)$ be its action on a basis of the target, modulo the **one** real direction given by the inclusions of those same basis vectors. Use $K=J E$ and $P$ the stack of $J$ applied to the individual embedded terms. Then
$$
 V/I\simeq \ker K/(\ker P+\ker E),\qquad
 d=\operatorname{rank}P+\operatorname{rank}E-\operatorname{rank}K-
       \operatorname{rank}\binom P E .
$$
This follows by taking the physical image and counting the intersection of the two kernels. Extend a basis of the denominator to a basis of $\ker K$ and take the added density lists. Gram matrices can replace the maps in their separate rank computations, using a sum of Grams for the stack. For instance if $S$ has orthonormal target columns, the real inner product for the action is
$\operatorname{Re}\operatorname{tr}(S^*O^*O'S)-\operatorname{tr}(S^*OS)\operatorname{tr}(S^*O'S)/\dim S$
for Hermitian inputs, with $\dim S$ denoting the column count. All action inner products use ordinary contractions with open boundary vectors or traces. Orthogonalization of MPS columns need only their overlap matrix. This also handles dependent generating lists by using an independent subset. In particular repeated open densities can have different scalar actions at different positions in the individual test.

**Length law.** Assume fixed injective MPS data after blocking, open with fixed product virtual boundary vectors or periodic. More generally take a fixed finite collection of such families with polynomial entries in finitely many generating parameters, and take the span of all coefficients. Require injectivity of a fixed block over the rational function field for each family. One can block to a common period and injective length. Work per length residue with a fixed larger end block when needed, assuming injection there too. Assume exact algebraic data for symbolic rank algorithms. The following statements concern fixed range and these fixed data.

1. For a repeated density the dimension is eventually constant in each residue. The test below gives a cutoff and representatives. For independent terms on a ring the dimension is eventually affine on residue classes and the formula is effective.
2. For independent open terms the dimension is also eventually affine on residue classes. The finite-length algorithm is effective. No effective last exceptional index for general open data is asserted.

For the proof, use the bond product conversion of §5 for each family separately. Explicitly send a block column labelled $a,b$ to $|a\rangle|b\rangle|0\rangle$ by a linear injection into a sufficiently large space, extending the independent columns to a basis first. This is an invertible change on its image. Contractions become fixed adjacent pairs $\sum_a |a,a\rangle$ and at the ends two fixed vectors. A replaced block interval has only its two exterior halves additionally exposed. Choose bases with each untouched factor as background. Thus the zero-action test for any nonempty pattern of deviations from background has a bounded stencil of starts. The empty pattern has one global sum. To impose a common scalar, subtract **one shared real unknown** times the background in each family, or one per start shared across families for $P$. It is unique once the parameters are fixed since at least one target is nonzero. Hence augmentation does not change kernel dimensions. Clear denominators in the fixed local stencils, separate polynomial coefficients and real and imaginary parts. No length-dependent denominators arise because the untouched factors have been normalized by the basis changes. For $E$ use the identity background in a product operator basis. This gives fixed linear relations repeated along the chain, bounded endpoint conditions, and a fixed number of summed rows, also for stacked maps.

For one repeated density, interior conditions become one copy per start type. For $P$ eliminate the unique scalar for each type locally. All remaining counts enter affinely, so ordinary polynomial minors give an eventual rank and a cutoff. For independent ring terms take Fourier modes of cells on the complexification of this real system. Away from the constant mode the rank per mode is the rank of a fixed Laurent polynomial matrix at the corresponding root of unity. A nonzero maximal minor has finitely many roots, and only roots of unity among these affect the answer. Test those orders and the constant mode separately. Complexification preserves the numerical dimension.

On an interval introduce delay coordinates for the bounded windows and running sums for the summed rows. This gives a fixed relation $B x_t=C x_{t+1}$ plus a fixed number of end equations, after absorbing a bounded number of boundary positions. One may take states consisting of successive overlapping windows of the actual variables and partial sums initialized at zero. Enforce overlap and each local equation once, putting any unmatched first or last equations at the ends. Auxiliary coordinates are then unique. For clarity, the Kronecker decomposition of the pencil reduces its paths to the following counts. A regular invertible block has endpoints related by $J^m$ for path length $m$. A nilpotent block in either orientation has only a bounded free end and zero at the far end for large $m$. A right singular block of row size $p$ is a shift on $p+1$ coordinates giving $m+p+1$ free consecutive values, with disjoint end windows for large $m$. A left singular block is a shift with both outer coordinates constrained, hence zero on long paths. The only remaining rank is that of bounded end equations with entries constant or from powers of fixed matrices. Each minor is a linear recurrence sequence, by direct sums and tensor products. Its zero set is eventually periodic by Skolem–Mahler–Lech, see [Bell](https://arxiv.org/abs/math/0501309). This proves the claim. For arbitrary length-dependent subspaces with no consistency hypothesis there can be no universal eventual law. On any chosen set of long ring lengths take the ferromagnet and on the rest take the entire Hilbert space. For $r\ge2$ the dimensions then switch between $r^2-1$ and zero.

## 8. Other conventions and comparison

For a one-site repeated density on the AKLT ring one can either impose that convention directly in §7 or use shift invariants in (3). A one-spin translation sends $z$ to $-z$ and preserves the tower, so averaging over all translates preserves the local denominator. Equivalently a two-periodic class fixed under the shift is represented by its one-site average. The known counts are $0,1$ at $r=1,2$, then $3k^2+k$ at $r=2k+1\ge3$ and $3k^2-2k+{\bf1}_{k\ {\rm odd}}$ at $r=2k\ge4$ from [the homogeneous computation](https://github.com/OpenRSI-Foundation/physics-commons/issues/1688). For one unwrapped repeated density on an interval use §7 with the single density tied, retaining the two open ends. This gives an all-range rank formula and local representatives even in that convention.

For the full spin-half ferromagnet the known result [#481](https://github.com/OpenRSI-Foundation/physics-commons/issues/481) is zero on intervals for $L\ge r$ and $r^2-1$ on rings for $L>2r$, with or without position dependence. In the latter case use a traceless Hermitian basis $K$ on $\mathrm{Sym}^{r-1}(\mathbb C^2)$ extended by zero. With $D=I\otimes K-K\otimes I$ and $Q$ projection onto $\mathrm{Sym}^r$, take $i(DQ-QD)$. The dimension difference from the full-space target in §7 uses this known result.

The comparison is with [Moudgalya and Motrunich](https://arxiv.org/abs/2209.03377), the [periodic single-state generalized parent Hamiltonian construction](https://arxiv.org/abs/2611.00203), [Han's periodic stabilization #427](https://github.com/OpenRSI-Foundation/physics-commons/issues/427), [#481](https://github.com/OpenRSI-Foundation/physics-commons/issues/481), the ferromagnetic extension catalogued as #1266 on [PC-3074](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3074), and [#1688](https://github.com/OpenRSI-Foundation/physics-commons/issues/1688). The main additional result is (1)–(3) and the lossless reduction of arbitrarily varying couplings, including open boundaries. The general construction does not claim a two-period rule for other MPS families or a closed polynomial count at arbitrary range.

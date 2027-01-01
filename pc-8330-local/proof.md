# Which early local commutators determine a spectral form factor when some transitions are invisible?

Denis Titov · PC-8330

## 1. Question and answer

Fix a finite invariant sector of dimension $D$, spectral width at most $W>0$, and a nonempty usable interval between the designated microscopic transient and saturation. Use the whole sector as energy range, sector-preserving local probes and $\hbar=1$. The data are time-resolved values of the **growth curve**

$$
 C_{A,B}(t)=\operatorname{Tr}\rho [A(t),B]^\dagger[A(t),B],\qquad
 A(t)=e^{itH}Ae^{-itH},\quad [\rho,H]=0 .
$$

I treat the question as asking for a criterion for the sector spectral comparison, with the entire time dependence available on that early interval. A growth exponent alone throws away information. Specify in advance the symmetry class, smooth-density subtractions $L_b$, smoothing probabilities $\mu_b$ with finite first absolute moments, and random-matrix target bands for

$$
 K_b=\frac{D+2\sum_{i<j}\int\cos(tg_{ij})\,d\mu_b(t)-L_b}{D},
 \qquad g_{ij}=|E_i-E_j|.
 \tag{1}
$$

This follows by expanding the squared modulus of the sector trace. One can average the raw terms over samples before subtracting a supplied ensemble baseline. All subtractions and calibrations must use the same units and normalization. In particular a separately specified complex mean trace cannot be deduced from gaps alone.

**Main result.** Write $N=D(D-1)/2$. For $D\ge4$ a single local Hermitian pair in §2, or a two-curve ladder contrast, can certify **all** $N$ pair contributions from just $m=N-q$ distinct positive gap witnesses, if

* $0\le q\le D-4$,
* the compatible signed additions of the witnessed gaps have rank $m-D+1$ (§4).

These conditions are on observations, with no test on the unseen levels. With witness intervals of radius $\delta$ the missing gaps have error at most $2\delta$ each. Visibility of all pairs, known spectral weights, level labels, and absence of hidden terms are unnecessary. There are disjoint, bounded-support projectors on a finite-range spin chain for which the **entire one-pair curve** is ambiguous at $q=D-3$, even with the corresponding rank test and known width. Thus the count guarantee under that test is sharp in the worst case. For missing pairs our guarantee assumes the rank test. We make no count-only assertion for all spectra. A different probe may remove the ambiguity.

The signed construction uses at most $4N+1$ times with a single center. Its accuracy cost can be extreme. Section 6 gives a weaker interval test with no gap separation requirement. Section 7 gives a more expensive necessary and sufficient identifiability test for finite grid comparisons with arbitrary stationary states and fixed local probes. It also distinguishes ambiguity of the whole early curve from inadequate time sampling.

**Decision.** Accept spectral agreement only when the joint enclosure is inside all prescribed bands, reject it when disjoint from the target set, and otherwise abstain or use the exact feasibility test. Include the uncertainty of $L_b$ divided by $D$. This answers a diagnostic question. It does not assert a random-matrix limit for any Hamiltonian.

## 2. Getting actual energy differences from local commutators

For §§2–6 use $\rho=I/D$. We require an accessible real signal

$$
 S(t)=c+\sum_{i<j} w_{ij}\cos(tg_{ij}). \tag{2}
$$

The coefficients may have either sign. The reduction is useful because the support of a general squared commutator can also include sums of two gaps. Here are ways to obtain (2).

**One Hermitian pair.** Take a sector rank-one local projection $P=|p\rangle\langle p|$ and a local projection $Q$ of any rank. Assume $H,P,Q$ real in a common basis. Put $p(t)=e^{itH}p$ and $s(t)=\langle p(t)|Q|p(t)\rangle$. Direct expansion gives

$$
 C_{P,Q}(t)=2s(t)(1-s(t))/D,\qquad (1-2s(t))^2=1-2D C_{P,Q}(t).
$$

Here $s(t)$ has form (2) with $w_{ij}=2p_i p_j Q_{ij}$ in a real energy basis. No flatness condition is imposed on $p$. In a grid where the branch is known, invert directly. For $PQ=0$, $s(t)\le (W|t|/2)^2$ by centering $H$ in its band and bounding the change of $p$. For $P=Q$, $1-s(t)\le(W|t|/2)^2$ in the same way.

There is also a test **without knowing the branch**. Since $b(t)=1-2s(t)$ is the expectation of an involution, $|b'|\le W$ by centering $H$. On a consecutive grid with spacing $h$, certify $|b|>\!Wh$ at the samples. There can be no sign change between them. Taking $S=(1-|b|)/2$ gives $s$ or $1-s$ throughout that grid. Either works in the signed test. With calibrated raw error $\eta_C$ and a lower bound $\beta>0$ for the square root throughout each input error interval, the error of the inversion is at most $D\eta_C/(2\beta)$ by differentiation. Clip to the physical range when applicable. An unknown raw offset cannot be discarded before this nonlinear operation.

For orthogonal projectors $b(0)=1$, so its analytic zeros cannot exhaust any open interval. A sufficiently fine short grid away from them works with exact readings. The positive version uses the known return branch $P=Q$ and $w_{ij}=2|p_i|^2|p_j|^2$.

**Ladder contrast.** Allow local operators and their adjoints preserving the sector. Use Kuang's identity from [#13849](https://github.com/OpenRSI-Foundation/physics-commons/issues/13849),

$$
 S=C_{A,B^\dagger}-C_{A,B}
 =D^{-1}\operatorname{Tr}(X(t)Y),\qquad X=[A^\dagger,A],\quad Y=[B^\dagger,B].
$$

The two crossed quartic traces in the commutator expansion exchange under reversal and cancel. The other terms give the displayed product by cyclicity. For real $H,X,Y$ the weights are $2X_{ij}Y_{ji}/D$ in a real energy basis. For $A=B$ the weights are $2|X_{ij}|^2/D$ even without reality. Add the two raw error bounds. A fixed offset on (2) is harmless.

## 3. Certifying unlabeled intervals in the presence of noise

Choose $0<hW<\pi$ and a center $t_*$ with $t_*\pm jh$ in the usable window for $0\le j\le J+1$. Take the symmetric average $D_j$ of these two readings of (2), put $D_{-j}=D_j$ and form

$$
 M_j=D_j-\tfrac12(D_{j+1}+D_{j-1}),\qquad 0\le j\le J.
$$

With $x_{ab}=\cos(hg_{ab})$ these are Chebyshev moments $M_j=\mathcal L(T_j)$, $T_j(\cos u)=\cos(ju)$, of the atomic measure

$$
 \sum_{a<b}w_{ab}(1-x_{ab})\cos(t_*g_{ab})\,\delta_{x_{ab}} . \tag{3}
$$

This uses only the supplied interval. The constant cancels. Zero gaps have zero weight. A per-sample error $\eta$ on $S$ gives a moment error $e=2\eta$. Write $\|P\|_T$ for the sum of absolute Chebyshev coefficients. This norm is submultiplicative by $2T_iT_j=T_{i+j}+T_{|i-j|}$. Thus $|\widehat{\mathcal L}(P)-\mathcal L(P)|\le e\|P\|_T$ for the available degrees, including polynomials selected from the readings.

**Signed witness.** For $y\in[\cos(hW),1)$, $0<r\le1$, and a real polynomial $P$ of degree at most $J-N$, compute

$$
 a=\widehat{\mathcal L}(P),\qquad
 b=\max_{0\le j\le N}|\widehat{\mathcal L}(P T_j)-aT_j(y)|.
$$

Accept a witness for $|x-y|<r$ if

$$
 |a|r^N > 2^N\big(b+e\|P\|_T\big). \tag{4}
$$

Indeed take $R$ to be the monic product of the factors $x-z$ over the distinct support points $z$ of (3) after cancellations. Then $\deg R\le N$, $\|R\|_T\le 2^N$ and $\mathcal L(PR)=0$. Expanding $R$ shows $|aR(y)|\le2^N(b+e\|P\|_T)$. If the interval were empty, $|R(y)|\ge r^N$, a contradiction. This also covers empty support. This witness needs no nonsingularity test on an $N$-dimensional pencil.

**Positive witness.** For nonnegative (3) one can instead test

$$
 \widehat{\mathcal L}\big((r^2-(x-y)^2)P^2\big)>
 e\|(r^2-(x-y)^2)P^2\|_T . \tag{5}
$$

The test polynomial is nonpositive everywhere outside the chosen interval. Only degrees through $2\deg P+2$ are needed. For nonnegative weights a single center with $Wt_*<\pi/2$ suffices for positive times. A multi-center version for later windows is given below.

**Finding candidates.** If exactly $m$ distinct atoms of nonzero weight remain, the $m$ by $m$ moment matrix on $T_0,\ldots,T_{m-1}$ is a square evaluation matrix times the diagonal of the signed weights times its transpose. It is nonsingular by polynomial interpolation. Solve for a polynomial with leading Chebyshev coefficient one of degree $m$ orthogonal to these $m$ tests. Invertibility forces it to vanish at all the atoms. Try possible $m$ if unknown. Use its roots as candidates and, for $P_i$, the product of factors through the other $m-1$ roots. With exact data $a_i\ne0$, $b_i=0$ in (4), and (5) also passes at every positive atom of a positive measure. For the signed test $J=N+m-1$ suffices. One may set $J=2N-1$ in advance. For positive data $J=2m$ suffices at the correct $m$. Except at finitely many zeros on a bounded time interval, a center preserves every nonzero combined line. With noisy data, a fit only proposes candidates. Accept exclusively by the inequalities, with outward error accounting. Strict tests at fixed radii persist at sufficiently small perturbation.

Map each witness back by decreasing $\arccos(x)/h$ on the physical range. Require disjoint closed enclosures $I_i\subset (0,W]$. A gap with multiple contributing pairs still supplies just one witness.

**Positive data at late centers.** If needed replace $D_j$ by a weighted combination at distinct positive centers $t_l$ in the window using real interpolation weights $\lambda_l$ for evaluation at zero from the $n$ nodes $t_l^2$. Require all shifts available and the same calibrated signal (2) at all centers. The cosine multiplier becomes $F(g)=\sum_l\lambda_l\cos(gt_l)$. Choose $n$ so that $\prod_l (Wt_l)^2/(2n)!<1$, possible within a bounded subinterval. Then $F(g)>0$ for all relevant gaps. Indeed the derivative in $u$ of $\cos(g\sqrt u)$ equals $-(g^2/2)\int_0^1\cos(vg\sqrt u)\,dv$. Iteration bounds the $n$th derivative by $n!W^{2n}/(2n)!$. The interpolation remainder gives $|F(g)-1|\le\prod_l(Wt_l)^2/(2n)!$. Increase $e$ to $2\eta\sum_l|\lambda_l|$. Both the sample count and the error amplification may increase greatly for this optional version.

## 4. Completing the unweighted pair multiset

Use formal labels $e_1,\ldots,e_m$, the basis of $\mathbb Q^m$. Build $R$ as the span of

$$
 e_i+e_j-e_k\quad\text{for distinct indices with}\quad
 (I_i+I_j)\cap I_k\ne\emptyset. \tag{6}
$$

For exact data use singletons. Check $q=N-m\le D-4$ and $\dim R=m-D+1$. In the quotient $\mathbb Q^m/R$ identify a vector with its negative **for counting only**. Mark the classes of the $m$ labels as known. For every $i<j$ enter each of $e_i+e_j$ and $e_i-e_j$ once into its sign class. Retain each unmarked class with at least three entries. Take any entry and apply the indicated signed operation to the corresponding interval centers, followed by absolute value. This yields one estimated missing gap per retained class.

**Theorem.** There are exactly $q$ retained classes. The estimates can be matched to all the remaining pair slots, with error at most $2\delta$ when every interval has radius at most $\delta$. Repeated numerical values must be kept separately.

*Proof.* In any compatible system choose one actual pair for each interval. They are distinct by disjointness. Orient the resulting graph of $m$ edges on $D$ energy indices from lower to higher. It is connected since the smallest cut of the complete graph has $D-1$ edges. Map each label by incidence $B e_i=f_v-f_u$, where $f_v$ are vertex coordinates. Then $\dim\ker B=m-D+1$.

Each triangle has a low, middle and high energy, since each selected difference is positive. Its signed cycle is present in (6). Triangles generate the cycle space here. Indeed a cycle with a chord splits. In a chordless cycle of length $l\ge4$ with no outside vertex joined to all its vertices, at least

$$
 l(l-3)/2+D-l\ \ge\ D-2
$$

edges are absent. This is impossible, so the cycle is a sum of triangles through a common outside vertex. Simple cycles span the kernel, for example by removing the fundamental cycles of a spanning tree. Thus $\ker B\subset R$. The rank check gives equality, including when the test was performed with **intervals**. It rules out any spurious relation independent of the true ones.

In incidence coordinates the known vectors are exactly the selected directed differences up to sign. Each missing difference $f_v-f_u$ has at least $D-2-(q-1)=D-q-1\ge3$ two-edge representations, one per common neighbor. Conversely, a sum of two distinct signed edges with a cancellation is a vertex difference. Without cancellation its two positive and two negative endpoints, counted with multiplicity, are fixed by the vector. There are at most two matchings between them. Once a matching is fixed there is at most one entry up to global sign, because the graph is simple. Distinct edges cannot give the zero vector. This proves the counting assertion. Evaluating the incidence vectors against the energies and using the triangle inequality proves the error bound. The reasoning works for every choice of witnesses. $\square$

Consequently, without identifying which energy belongs to which site, the error in (1) due to these estimates is at most

$$
 \frac{2(m+2q)\delta}{D}\int |t|\,d\mu_b(t). \tag{7}
$$

With exact data the polynomial step can use the roots themselves. In the special case $m=N$ there is no completion to do and the rank check is redundant. For a sufficient condition for success at $q>0$, let all unordered three-term sums of levels, allowing repetitions, be distinct. This implies distinct nonzero pair lengths. Any signed addition of three such oriented lengths forces cancellation of endpoint multisets, hence a triangle. The rank condition therefore holds at exact values and for sufficiently narrow enclosing intervals. This condition is only an existence tool. The algorithm never assumes it of alternative completions.

## 5. Sharpness, locality and examples

### One pair on disjoint sites

Use the one-excitation sector of $D$ spins with a real symmetric hopping matrix. Let $P$ measure occupation at site 1 and let $Q$ project on occupation of exactly one of sites 2,3. In the sector $Q$ has rank two. Use the tracial sector state. Specify the first three site vectors in the energy basis by mutually orthogonal real rows $p,u,v$, normalized separately. Then $Q$ is the sum of the projections on $u,v$.

All these examples permit hopping of range at most three. Starting with these rows, process orthonormal vectors in order. At step $i$ append the normalized component of the diagonal energy matrix applied to row $i$ outside the span constructed so far. At breakdown append any orthogonal unit vector if room remains. After this step the image of row $i$ lies in the first $i+3$ vectors or the complete space. Symmetry gives the stated band. Site fields and real number-conserving spin exchange realize this matrix on the sector. Two starting rows similarly give range two.

For $D=6$ use

$$
 \begin{aligned}
 E&=(0,1,4,13,32,71),& p&=(2,1,1,1,1,1),\\
 u&=(0,1,1,-3,1,0),& v&=(1,1,1,0,-2,-2).
 \end{aligned}
$$

The visible positive lines of $s$ are
$1,3,4,9,12,19,28,31,32,39,67,70,71$.
The two missing pairs join 13 to 0 and 71. Test (6) has rank 8. In particular $13=1+12=4+9=32-19$ and $58=70-12=67-9=39+19$. The quotient test certifies these identities without access to the matrix or energy labels. Some weights are negative. The data-side computation in §8 recovers both missing lines from one early curve.

For an ambiguity replace the last two rows by

$$
 u'=(0,0,1,-2,1,0),\qquad v'=(1,1,1,0,-1,-3).
$$

Compare $E$ with $E'=(0,1,4,23,32,71)$ with the same rows. Only the amplitudes through $u'$ involve the moving level. Reflection about the midpoint of 4 and 32 exchanges its two weighted differences with **equal** coefficients. The entire $s$ and thus the raw $C$ are identical. Both widths are 71. The common 12-line test has rank 7. The missing multisets are $\{12,13,58\}$ and $\{22,23,48\}$. The sums of squared gaps are 22865 and 22505. At $t=\pi/4$ the second squared trace exceeds the first by $4+2\sqrt 2$, since the five common levels contribute $1+\sqrt 2$ to the trace. The discrepancy persists under sufficiently narrow positive smoothing and a common subtraction. This establishes a possible spectral ambiguity, without assigning either example a statistical universality class.

**All $D\ge4$.** Put $M=D-3$. Take levels $(4,1,16,4^3,\ldots,4^{D-1})$ and replace 4 by 13 in the second system. Choose

$$
 p=(1,1,2,\mathbf1_M),\qquad
 u=(-4,2,1,\mathbf0_M),\qquad
 v=(0,M,-2M,3\mathbf1_M).
$$

They are orthogonal. The first level has just the two equal-weight connections to 1 and 16. The other $D-1$ form a complete graph, since the only possible cancellation is proportional to $2/21-2/(5+9/M)\ne0$. The measured lines agree exactly under reflection, and the unmeasured distances to the final $M$ levels all decrease by 9. The powers of four have unique unordered three-term sums by base-four expansion. Thus there are no spurious exact triples in the common list. Its actual triangles span the cycles (a clique and one triangle), so the rank check passes. The count $q=D-3$ is the obstruction. This proves sharpness for the same local measurement protocol.

**A positive two-curve variant.** For the first six levels take two normalized site rows with squared components $(4,1,1,0,1,2)/9$ and $(0,1,1,3,4,0)/9$, with just the second row's component at 32 negative. Orthogonality follows from $1+1-2=0$. Sum the two recovered single-site returns. It has the same 13 visible lines. With the second row's squared components changed to $(0,0,1,7,1,0)/9$ and the same sign convention, both self curves agree under the same reflection. Even the two-site transition probability is unchanged because the first row vanishes at the moving level.

### Interacting chains beyond the one-excitation sector

In the real tilted Ising chains $\sum (h_i Z_i+k_i X_i)+\sum J_i Z_i Z_{i+1}$ use the full space $D=2^n$. The end-spin construction of Titov [#5672, §3](https://github.com/DTitovAI/physics-commons-research/blob/7ba766e42af6f6f250620d9943ce62756feb28e6/pc-8330-commutator-increments/proof.md) gives, at each finite length, boundary $Z$ with nonzero off-diagonal entries and no nontrivial balanced energy relation of mass at most eight. Only visibility and the three-term consequence are used here. To see why the latter is generic within this family, the squared product of differences of distinct formal three-sums is symmetric in the levels, hence polynomial in the couplings, and nonzero somewhere by that construction. For either end the full signed-gap visibility determinant of Kuang [#13849](https://github.com/fykuang02/open-problem/blob/4669e3a7af8d90b8fa7dae3fee747c527fd2e0fb/problems/PC-8330/README.md) is polynomial by iterated commutation and nonzero somewhere by reflection. The product is nonzero off a proper algebraic set. Thus both ends and the three-term property can be used simultaneously.

Here is a way to lose any fixed number $q$ of lines on purpose in a long enough chain. For the left end put

$$
 X=\prod_{g\in F}(\operatorname{ad}_H^2-g^2 I)\, Z_1,
 \qquad \operatorname{ad}_H O=[H,O],
$$

where $F$ consists of $q\le D-4$ distinct positive gaps and $I$ here denotes the identity superoperator. The traceless, real Hermitian result is supported on at most $2q+1$ sites by nearest-neighbor locality. In the energy basis it vanishes off diagonal precisely on the selected pairs. It is a self-commutator on this block. Indeed diagonalize the local matrix with eigenvalues $d_i$ in descending order. Their partial sums $s_i$ are nonnegative with final sum zero. The shift $A|i\rangle=\sqrt{s_i}|i+1\rangle$ with last image zero satisfies $[A^\dagger,A]=X$. Use $Y=Z_n$ at the other end in the contrast of §2, realized by the same shift prescription. For disjoint support take $n>2q+1$. All remaining lines occur, so the theorem applies on a sufficiently fine and accurate grid. This is an engineered existence example. The design uses the frequencies to be suppressed, the decoder does not. The claim of invisibility here concerns the contrast. The one-pair example above concerns the raw curve itself.

## 6. A direct bin bound when too few lines separate

For the positive version of (3) one can keep groups of close frequencies unresolved. This option does not use (6). Choose $k\le N$ real test polynomials $p_i$ of degree at most $(J-2)/2$. Use the measured matrices

$$
 (\widehat G,\widehat B,\widehat Z)_{ij}
 =\widehat{\mathcal L}\big((1,x,x^2)p_ip_j\big)
$$

with the formula applied componentwise. Set $\epsilon=e\sum_i\|p_i\|_T^2$ and require $\gamma=\lambda_{\min}(\widehat G)>\epsilon$. Obtain the generalized eigenvalues of the two measured pencils with denominator $\widehat G$, clipping them respectively to $[\cos(hW),1]$ and $[0,1]$. Call the resulting lists $\hat y_i,\hat z_i$. Define

$$
 d=2\epsilon/\gamma,\qquad U=\min\{k,N-k,\ \sum_i(\hat z_i-\hat y_i^2)+3kd\}.
$$

A negative $U$ indicates inconsistent bounds or inputs. For $f(x)=\int\cos(t\arccos(x)/h)\,d\mu_b(t)$ with bounded first two derivatives on the physical interval,

$$
 \sum_{a<b} f(x_{ab})\ \in\
 \sum_i f(\hat y_i)+(N-k)[\min f,\max f]+[-R,R],
 \qquad R=kd\|f'\|_\infty+U\|f''\|_\infty/2. \tag{8}
$$

Here $a,b$ in the sum denote level indices. For a grid time $lh$ use $f=T_l$. Apply the normalization in (1).

*Proof.* Each matrix has operator error at most $\epsilon$ by the polynomial norm bound and Cauchy–Schwarz. For any fixed unit vector the true Rayleigh quotient has modulus at most one. Subtracting the two quotients with the measured denominator shows that the error of the quotient is at most $d$. The min–max principle gives the same bound on each ordered eigenvalue, preserved under clipping.

Use a diagonal matrix $X$ on the $N$ pair slots with entries $x_{ab}$, **including slots of zero weight**. Evaluate the tests at the slots, multiply the rows by square roots of their masses in (3), then multiply on the right by $G^{-1/2}$. This gives an isometry $V$. Write $Y=V^*XV$. Then

$$
 \Delta=\|(I-VV^*)XV\|_F^2
 =\operatorname{Tr}(V^*X^2V)-\operatorname{Tr}(Y^2)\le U .
$$

Indeed the singular values in the residual are at most one and its rank is at most $\min(k,N-k)$. Eigenvalue errors in the two traces add at most $3kd$. Rotate the columns of $V$ to diagonalize $Y$. In each column the linear Taylor term at its true Ritz value vanishes on taking the expectation. The total quadratic error is at most $\Delta\|f''\|_\infty/2$. Replacing true values by estimates costs at most $kd\|f'\|_\infty$. The trace on the orthogonal complement gives the remaining interval. This proves (8), without equating a measured weight to a count of levels. Conditioning enters through $\gamma$, which may be tiny.

## 7. When is *any* verdict forced by the early curve?

There is a general decision criterion even if no special contrast, branch or rank test works. Its role is to separate intrinsic nonidentifiability from failure of a particular reconstruction. The complexity can be much higher than that of §§3–4.

Consider all finite Hermitian sector generators of width at most $W$, with given local probe matrices restricted to that sector. Allow a fixed or unknown stationary density matrix there. No spatial range bound on the generator is assumed in this section. Choose $0<hW<\pi/2$ and read one or more raw curves at integer multiples $jh$ in the early interval. Fix finite discrete smoothing bins on the same time lattice, including times outside the early interval. The following is an exact polynomial decision procedure with real algebraic input data (in particular $\cos(hW)$, probes, sample intervals and comparison constants) or a criterion over exact reals otherwise.

1. Introduce a complex $D$ by $D$ variable $U$ with $U^*U=I$, $(U+U^*)/2\succeq\cos(hW) I$, $(U-U^*)/(2i)\preceq0$. Impose the supplied state or $\rho\succeq0,\ \operatorname{Tr}\rho=1$, and in either case $[U,\rho]=0$.
2. At each input time substitute $(U^*)^j A U^j$ for $A(t)$ and impose the reading intervals, including any declared common-offset variable if appropriate. At any test time $lh$ use $|\operatorname{Tr}U^l|^2$ in (1). Negative indices use adjoints.
3. Test feasibility both with all the spectral bands imposed and with the disjunction of their violations. If both are feasible, no diagnostic on these observations alone can decide agreement throughout the stated model. If exactly one is feasible it gives the verdict. Neither means model or data inconsistency.

Indeed one can subtract the lowest energy before exponentiation without changing observables. Conversely the eigenvalues of every feasible $U$ lie on the arc $e^{-i\theta}$, $0\le\theta\le hW$. The unique phases there divided by $h$ give a physical Hermitian generator with the same eigenspaces, so stationarity lifts as well. All conditions in the test use only polynomials in real and imaginary parts, including principal minors for semidefinite inequalities. Real closed field quantifier elimination gives termination for algebraic inputs. A known narrower dynamical model would need additional constraints. In particular a feasible ambiguity in this broad class need not survive such a restriction.

**Finite reduction of an entire exact window.** On expanding a raw curve there are at most $D^4$ distinct frequencies of the form $E_i-E_j+E_k-E_l$ in $[-2W,2W]$. Each term contains only two evolved probe factors. This also holds for non-Hermitian probes and an unknown stationary state. For two candidate systems the union has at most $2D^4$ frequencies. Equality on that many consecutive samples implies equality everywhere, since $4Wh<2\pi$ and the corresponding Vandermonde matrix has distinct nodes. Such a grid fits in every open interval by making $h$ sufficiently small. Conversely equality anywhere on an open interval implies equality everywhere by analyticity. Thus the exact-data test with this grid has the same discriminating power as the entire early curve. It is also equivalent to asking if any two indistinguishable curves can differ in the specified verdict. Noise changes the question to the specified finite input intervals. The exact analytic-continuation conclusion does not apply to them.

For general smoothing (1) with known tail control, polynomials in $\cos(hg)$ approximate the continuous even bin integrand uniformly on $0\le g\le W$, by polynomial approximation on $[\cos(hW),1]$. The corresponding sums use $|\operatorname{Tr}U^l|^2$ by the Chebyshev identity. A uniform approximation error $\xi$ adds $2N\xi/D$ to the bin error. Certified approximations suffice away from the decision boundary.

**Physical interpretation.** A transient exponential near an unstable saddle in an integrable model cannot by itself produce a positive decision. Within the measurement model every system passing a certificate must actually have the stated spectral statistic in band. If a separate effect corrupts the readings by a known amount, add it to the raw uncertainty before branch tests and moment bounds. An unbounded unmodeled contamination permits no such inference. No part of the procedure requires an exponential window. A system with power-law growth can be tested on the same terms. Even the single-pair reflection example has a rising quadratic initial regime since the amplitude along $u'$ has nonzero first derivative. Identical growth can coexist with distinct spectra. A band match at finitely many bins is precisely that test, with no inference of classical chaos, microscopic mechanism, or all higher correlations. An absent usable interval precludes this early-time protocol.

## 8. Exact reproducible checks

The [script](check.py) uses integer and rational arithmetic. [Output](check.txt). Separate example generation from the tests on data. In particular no list of gaps is handed to the reconstruction. The candidate generator fits a polynomial of degree 13 and checks for sign changes on a half-integer frequency mesh. It simply tries integer centers in the resulting bins. This convenience for synthetic data is not needed by the theorem. A missed root, a wrong degree or an inaccurate proposed center cannot bypass (4) or (5).

* Positive case. Use $W=72$, $h=1/4000$, times $jh$ for $1\le j\le55$, center $28h$, $J=26$. Set $B=10^{200}$, $A=10^{60}$. Each of the two synthetic returns is evaluated on the scale $B$, rounded down after combining terms, then converted to a raw rational commutator. A cosine argument has modulus below one. The 75 even Taylor terms through degree 148, each floored in magnitude at scale $B$, have total error below $76/B$ by the alternating-series remainder. Projection onto $[-1,1]$ cannot increase error. The weighted return has error below $77/B$ since the cosine coefficients sum to one. Raw error $100/B$ per curve is conservative. The true and generated returns exceed $3/4$ by the bandwidth bound and direct check, respectively. On this branch the inversion is Lipschitz with constant $D=6$ between the two readings. Use $e=2400/B$ after adding them and taking differences.
* Signed case. Use the one-pair construction of §5, $W=72$, $h=1/5000$, $1\le j\le57$, center $29h$, $J=27$, $B=10^{410}$, $A=10^{365}$. There are 120 terms and the remainder is below $1/B$. The script checks that the absolute coefficient sum is at most two. The error on $s$ is below $243/B$, raw error at most $300/B$. The smaller root is less than $1/4$ in both cases by bandwidth and direct check. Use $e=3600/B$. There is no floating-point decision in the certificate.
* In both cases the synthetic raw readings are rational and decode exactly by an integer square root. The code checks the true-to-reported error, using the branch segment joining true and reported values. It does not require all readings in the full error box to be realizable. For these windows the bandwidth bounds also leave strict slack on that branch. Use trial $y_i=a_i/A$ obtained by flooring the scaled cosine of the proposed gap, with error below $2/A$, and $r=10^{-16}$. For integer proposals from 1 to 71, the magnitude of the cosine derivative with respect to the gap is at least $h^2/4$ throughout the stated error intervals, since $\sin u\ge u/2$ there. This certifies gap radii $10^{-8}$ and $2\cdot10^{-8}$ respectively.
* In (4) and (5) take $P_i=\prod_{j\ne i}2(Ax-a_j)$. The first attempt with 20-place polynomial zeros missed nine positive certificates. Retaining more digits in the zeros sufficed at the same interval radius. The script works with $4B M_j$ for the reported moments and twice that scaling for the products with $T_j$ in (4). It uses the negative of the polynomial with factors $4(Ax-a_i)^2-4(Ar)^2$ in (5). Every inequality is strict. The two tests each give the two missing centers 13 and 58 with three representations each. At the next deficit the script verifies equality of all Fourier coefficients in the ambiguous signals. It also checks every allowable deletion set for one distinct-three-sum spectrum in each of dimensions 4 through 7 and the degree-two obstruction through dimension 16.

These are deliberately high-precision demonstrations. They make no estimate of laboratory precision, do not identify the onset of a post-transient interval for a physical sample, and do not constitute a random-matrix fit to six levels. The theorem allows other windows. The examples check reconstruction and its failure.

## Appendix. What can be recovered stably at a sampling collision?

Here is a separate useful calculation motivating the distinction between aggregate weights and pair counts. Suppose the instrument supplies a sample and the zeroth and first integrals on each sampling cell (in normalized cell time). For a carrier $x$ in radians per step the column at $j=0,\ldots,L-1$ is

$$
 a_j(x)=e^{ijx}(1,F_0(x),F_1(x)),\qquad F_l(x)=\int_0^1 u^l e^{ixu}\,du.
$$

Take known nominal carriers $x_k$ from at most three representatives $\theta-2\pi,\theta,\theta+2\pi$ per distinct phase $\theta\in[-\pi,\pi)$. Fit both columns $a(x_k),a'(x_k)$ by least squares. If $L$ is at least twice the number of phase classes, the design has positive smallest singular value $\sigma$. Indeed the confluent Vandermonde columns $e^{ij\theta},je^{ij\theta}$ are independent (equivalently by Hermite interpolation). The coefficient of $je^{ij\theta}$ first kills the derivative columns within a class and the constant part then kills the ordinary ones. This uses independence of the three channel vectors. For $\theta\ne0$, $F_0=(e^{i\theta}-1)/(ix)$ and $F_1=(e^{i\theta}-F_0)/(ix)$ give the three polynomial degrees zero through two in $1/x$ with nonzero leading coefficients. At zero the middle vector is $(1,1,1/2)$ and the others are $(1,0,\pm1/(2\pi i))$.

For true lines $x_k+d_{ka}$ of coefficients $c_{ka}$, and absolute channel error at most $\eta$, the joint Euclidean error in the fitted sums $\sum_a c_{ka}$ and first moments $\sum_a c_{ka}d_{ka}$ is at most

$$
 \frac{\sqrt{3L}\eta+\frac12\sqrt{3\sum_{j=0}^{L-1}(j+1)^4}
              \sum_{k,a}|c_{ka}|d_{ka}^2}{\sigma}.
$$

Taylor's formula gives this because each component of the second derivative is bounded by $(j+1)^2$. A constant offset is absorbed into a nominal zero carrier, with its total constant coefficient estimated. For a symmetric splitting the column average and central divided difference tend to $a,a'$ with quadratic error by the same derivative estimates through order three. There is no inverse within-cluster distance in the bound. Knowing the nominal groups or independently enclosing their uncertainty is essential. Even perfect recovery of sums does not determine unweighted multiplicity. Two coincident unit coefficients and one double coefficient are identical. Sections 3–4 use actual gap witnesses and incidence relations instead. They do not require cell integrals.

## References

* [Physics Commons PC-8330](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8330). Source and interpretation of the spectral comparison. See García-Mata, Jalabert and Wisniacki, [Out-of-time-order correlators and quantum chaos](https://arxiv.org/abs/2209.07965), and Xu, Scaffidi and Cao, [Does scrambling equal chaos?](https://arxiv.org/abs/1912.11063), for the saddle issue.
* Qingyun Qian, [#3022, calibration and branch recovery](https://github.com/QingyunQian/OpenProblemHunter/blob/eb19b7fac37f4590b645cedc0e3dffc3d23f9e98/problems/PC-008330-commutator-calibration/proof.md). I use the projector identity. Here a higher rank second projection can give signed weights. No weight-to-flatness approximation is used.
* Denis Titov, [#5672, commutator increments](https://github.com/DTitovAI/physics-commons-research/blob/7ba766e42af6f6f250620d9943ce62756feb28e6/pc-8330-commutator-increments/proof.md). The earlier method resolves a maximal list of four-index frequencies and uses a midpoint rule. Its spin induction supplies the visibility example, not the present completion step.
* Feng-Yuan Kuang, [#13849, opposite ladder orientations](https://github.com/fykuang02/open-problem/blob/4669e3a7af8d90b8fa7dae3fee747c527fd2e0fb/problems/PC-8330/README.md). I use the contrast and two-end argument. Its full ordered-gap rank test fails when any pair is invisible. On the same real contrast data the new result permits $D-4$ missing pairs subject to (6). The one-pair theorem uses different data.
* Robert Connelly, Steven J. Gortler and Louis Theran, [Reconstruction in one dimension from unlabeled Euclidean lengths](https://arxiv.org/abs/2007.06550). Reconstruction on a line from an unknown three-connected measurement graph, including small errors, has substantial prior work. Their result uses a high-probability hypothesis and reconstructs the configuration and graph. Here a deterministic sufficient rank check on compatible triangles recovers just the missing pair multiset with an interval bound. The degree-two ambiguity is a reflection, realized here with equality of local quantum growth curves. No general novelty of graph reconstruction or of Prony interpolation is claimed.
* Saugata Basu, [Algorithms in Real Algebraic Geometry: A Survey](https://arxiv.org/abs/1409.1534). Background on the exact feasibility step in §7.

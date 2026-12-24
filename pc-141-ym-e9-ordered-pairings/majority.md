# A majority criterion for the representatives in YM-E9

This is a second sufficient condition for (4) in [the main proof](proof.md). The vacuum probability can stay strictly below one. The price is additional separated periodic data of every **fixed** order, plus clustering in the chosen phase. The result concerns the original mesh sequence. It does not prove that the physical four-dimensional Wilson trajectory meets the conditions.

## 1. Statement and inputs

Keep the transfer, labels, target and the word hypotheses of §1 of the main proof. In particular the selected target is given, with a nonzero vacuum complement, a total centered family there and no zero-energy mass on that complement. We change the scalar hypothesis. Require
$$
 \limsup_k\limsup_N\sum_i p_i^{1/3}<\infty,\qquad
 \liminf_k\liminf_N p_0>1/2 .                                      \tag{M1}
$$
Thus on a tail $p_0\ge c>1/2$ and the sum is at most a fixed $K$. The tail in $N$ may depend on $k$. Two tests involving only unnormalized integrals at the same coupling and spatial volume suffice. Bound $R(\lfloor M/3\rfloor,M)$ of [the partition note](sections.md) uniformly and keep $Z_{\rm raw}(2M)/Z_{\rm raw}(M)^2$ above $1/2$ by a fixed margin. Indeed the latter equals $\sum p_i^2\le p_0$. Alternatively a single ordered upper bound strictly less than $2^{2/3}$ on that $R$ suffices since $R\ge p_0^{-2/3}$.

Use an individual slab $A$ and also each of the pairwise sums $A_\alpha+A_\gamma$, $A_\alpha+iA_\gamma$ after common empty padding. It suffices to impose the following for each such probe separately. Let $D=2r+n$, $n=2\lfloor b/a\rfloor$, and $B(v)=A^*T^v A$. Each extra condition is required for a fixed finite experiment on its own tail of volumes. **No** uniformity in the order of an experiment is required.

1. For each $m\ge1$ assume fixed-$k$ mesh limits of
$$
 Z^{-1}\operatorname{Tr}\prod_{j=1}^m [B(n_j)T^{g_j}],
 \qquad \sum_j (2r+n_j+g_j)=M .                                   \tag{M2}
$$
At the center all $n_j=n$, and the $g_j$ split the remaining steps as equally as possible. Allow independent small physical changes in the $n_j$ and in $g_1,\ldots,g_{m-1}$, compensating in $g_m$, with integer rounding as in the main proof. Only a neighborhood at each fixed $k$ is needed. Also assume a bounded mesh limsup at fixed $k$ for the $2m$-fold reading with $n_*=\lfloor b/a\rfloor$ instead of $n$, first $2m-1$ outer gaps $h=\lceil M/(2m)\rceil-2r-n_*$ and one final gap adjusted to fit. This is a balanced separated reading with at most $2m-1$ steps removed from its final gap.
2. For $v=n$ or a fixed small physical shift $z$ of it, write $Y_1=B(v)$, $d_1=2r+v$. Repeat
$$
 Y_{2j}=Y_j T^{u_j}Y_j,\qquad d_{2j}=2d_j+u_j
$$
using fixed positive physical gaps $a u_j\to s_j$. Write $m_z=\int e^{-z\omega}\mu_A(d\omega)$ for the target two-slab reading. For any fixed dyadic $l$ and any $\epsilon>0$, require some choice of finite positive $s_j$ for which
$$
 \limsup_k\limsup_N Z^{-1}\operatorname{Tr}(T^{M-d_l}Y_l)
                    \le m_z^l+\epsilon .                           \tag{M3}
$$
Only $l=2$ is needed at $z\ne0$. This holds, for example, if these fixed separated readings converge to the corresponding single-phase products with ordinary two-cluster factorization. To see this, choose the innermost gap large first so the two-block reading is close to $m_z^2$, then keep this entire experiment fixed and choose the next gap large. Continue finitely many times, using continuity of repeated squaring. Each block is self-adjoint. The resulting gaps are fixed before either regulator limit. The assumption requires a match for products in that phase, which a mixture need not have.

**Conclusion.** Under these hypotheses (4) of the main proof holds, including the ordered norm approximation to the original centered columns, using arbitrarily short extra time translates. In particular the excited probability need not tend to zero. The strict majority in (M1) is sharp as a uniform limiting threshold for this abstract transfer implication, even with all the periodic word data in §6 below. This is not a claim of a sharp threshold for Wilson measures.

The main difficulty is that the dominant sector can move as the mesh varies. Uniform agreement of integrals against bounded frequency tests for every *pair* of limiting spectra does not alone provide simultaneous common weights. Section 4 deals with that distinction.

## 2. Common moments at a fixed volume

Use a subsequence extraction as in §2 of the main proof, at fixed sufficiently large $k$. The ordered probabilities have a summable majorant $K^3/(i+1)^3$. Thus the limiting positive probabilities sum to one and give discrete energy levels $e$ with finite multiplicity. In every extraction the vacuum is the unique rank at energy zero by $p_0\ge c>1/2$. The probability of each rank in level $e$ is denoted by $p(e)$. On the direct sum of the source level matrix algebras put
$$
 \varphi(X)=\sum_e p(e)\operatorname{tr} X_e .
$$
For one probe write $X_\omega$ for the positive matrix with blocks $D^A_{e,\omega}$ of (7) in the main proof. Explicitly, with $d_0=\lim_N aD$ and $A_{e+\omega,e}$ the extracted block,
$$
 (X_\omega)_e=e^{d_0 e-2b(e+\omega)}A_{e+\omega,e}^* A_{e+\omega,e}.
$$
Missing blocks are zero. Frequencies here can have either sign. The common two-slab measure has atoms $\varphi(X_\omega)$. Frequencies outside its countable support have all blocks zero.

**Claim.** For every fixed $m$ on its volume tail, the quantities
$$
                  \varphi(X_{\omega_1}\cdots X_{\omega_m})          \tag{M4}
$$
are independent of extraction, with the order of factors as displayed. No simultaneous diagonalization of the $X_\omega$ is used.

Here are details justifying the claim for arbitrarily many insertions. In particular an unproved absolute summability of all paths in a long cyclic trace would be insufficient. Set
$$
 U=T^{n_*/2} A T^{h/2}.
$$
At fixed $k$, $\|U\|_{4m}$ in Schatten norm is bounded along the mesh. In fact $\operatorname{Tr}(U^*U)^{2m}$ is no larger than $Z$ times the auxiliary reading in input 1. One final $T^h$ can be replaced by the shorter closing power because the other factors form the positive product $B_* T^h B_*\cdots T^h B_*$, $B_*=B(n_*)$. Also $Z=1/p_0\le 1/c$.

By cyclicity, (M2) is the normalized trace of the product of
$$
                 U^*T^{n_j-n_*} U T^{g_j-h}.
$$
For each fixed $m$ and large enough $k$, shrink the variation box so $(n_j-n_*)a>b/2$ and $g_j-h>M/(3m)$ on the eventual mesh tail. We can use complex variations in **physical** units by allowing arbitrary imaginary parts divided by $a$ in the exponents, with the same compensation. The destination factors have operator norm at most one. The source factors are bounded in Schatten $2m$-norm because
$$
   \operatorname{Tr} T^{M/3}=Z^{1/3}\sum_i p_i^{1/3}\le c^{-1/3}K .
$$
A projection to energies above $W$ on one destination costs a factor at most $e^{-bW/2}$. On one source it costs at most $e^{-Ma W/(6m)}$ in addition to the bound from the last display, by splitting off $M/(6m)$ steps. These estimates ignore kernel modes, which are killed by the positive real time powers.

For clarity, the trace bound used here only needs a constant depending on the number of factors. For a product of $s$ factors its singular value of index $s(j-1)+1$ is bounded by the product of the $j$th singular values. Restrict the input to the subspace where the input to each successive factor avoids its first $j-1$ right singular directions. This costs at most $s(j-1)$ dimensions of codimension. Bounded factors may simply be estimated in operator norm. Sum the estimate in blocks of $s$ singular values and apply scalar Hölder with $2m$ exponents $4m$ and $m$ exponents $2m$, whose reciprocals sum to one. This gives the stated uniform tail control by telescoping one inserted cutoff at a time.

Truncate sources and destinations at $W$ away from limiting energies. The resulting sums are finite and converge on every extraction for each fixed physical variation. Use unrounded complex changes for analytic continuation. For real changes the rounded and unrounded versions have the same limit, first on the finite sums and then by the tail bounds. The limiting functions are analytic on a smaller tube by locally uniform approximation. They agree on a real box by input 1, so they agree on the tube by one-variable uniqueness applied successively. On its imaginary axes the limiting sums are uniform limits of finite trigonometric sums, since the tail bounds do not involve the imaginary parts.

Take the Fourier coefficient with destination frequencies $\omega_1,\ldots,\omega_m$ and all $m-1$ outer frequencies zero. Equivalently, multiply by the conjugate of the desired exponential and average over growing centered boxes on the imaginary axes. Uniform approximation justifies taking this mean on finite truncations first. The compensating last gap subtracts its source energy from every varied energy. The zero outer frequencies force all sources around the cycle to have equal limiting energy $e$. Each destination is then at $e+\omega_j$. The remaining weight, including $1/Z$, is $p(e)$ times the product of the displayed block factors. This gives (M4). The required summability over levels also follows from the next paragraph. Equality is taken **after** the mesh limit, including when several distinct ranks coalesce.

## 3. Detecting the vacuum at a fixed frequency test

For the following estimates we can take the energy basis in a cluster to be that of any extraction. Let $X(z)=\sum_\omega e^{-z\omega}X_\omega$ and $X=X(0)$. These positive sums exist blockwise by the two-slab bounds. For each fixed dyadic $l$,
$$
 \limsup_{k\to\infty}\ \sup_{\text{extractions}}\varphi(X(z)^l)
                           \le m_z^l                                \tag{M5}
$$
in the range of (M3). Here and below the trace of a block observable means its expectation under the probability trace $\varphi$. To verify it, keep finitely many source energy levels and their corresponding clusters of lattice ranks. In each cluster take a basis diagonalizing the limiting block $X(z)_e$. Regard those basis vectors $v$ as fixed combinations of the lattice ranks. The restricted entries of $Y_1$ converge after multiplying by $e^{e\lim_N ad_1}$ to $X(z)_e$. This follows by truncating the destination sum, with tail suppressed using the shorter gap as in §2. For such a unit $v$ in a cluster with projection $P_e$ at that mesh,
$$
 v^*Y_{2j}v\ \ge\ \min_{i\in P_e}\lambda_i^{u_j}\,\|P_e Y_j v\|^2
 \ \ge\ \min_{i\in P_e}\lambda_i^{u_j}\,(v^*Y_j v)^2 .
$$
Use the minimum closing weight on that same cluster to lower bound its contribution to the trace of the positive $Y_l$. After taking the limit, all powers combine to $e^{-L_k e}/Z_\infty=p(e)$, where $Z_\infty$ is the extracted limit. Thus the trace bounds the weighted sum of the $l$th powers of the block eigenvalues. Exhaust the finite sets of levels, take the outer upper limit and use (M3) with arbitrarily small error. This argument also gives finite moments at each needed order for every sufficiently large fixed $k$.

The trace of $X(z)$ converges to $m_z$ in the outer limit by the two-slab input. Thus $\varphi((X(z)-m_z I)^2)\to0$ uniformly over extractions by (M5) with $l=2$. The vacuum entry has weight at least $c$. Its value therefore tends to $m_z$. The two-sided exponential bounds near zero imply weak convergence of the vacuum spectral measures to the target, by truncation and transform uniqueness as in the main proof. The unprojected mass at frequency zero vanishes in this outer limit because the target has no atom there.

For any real test $0\le f\le1$ on the common countable set of frequencies, put $X_f=\sum_\omega f(\omega)X_\omega$. Then $0\preceq X_f\preceq X$. Ordered eigenvalues on each block give $\varphi(X_f^l)\le\varphi(X^l)$. For each fixed integer $m$ the moments $\varphi(X_f^m)$ agree across extractions on a tail of volumes. First take finite sums using (M4), then increase the frequency sets. In each block ordered eigenvalues converge, and a higher dyadic moment gives summability. Products in (M4) themselves have absolutely summable block traces for fixed frequency lists by the trace bound in §2 with $m$ equal exponents and scalar Hölder over levels, using $0\preceq X_\omega\preceq X$.

Write $x_f^\rho$ for the scalar vacuum entry of $X_f$ in extraction $\rho$. We obtain
$$
 \sup_{\rho,\rho',\,0\le f\le1}|x_f^\rho-x_f^{\rho'}|
                           \longrightarrow0 .                      \tag{M6}
$$
If not, choose a sequence of volumes, pairs of extractions and tests witnessing a fixed discrepancy. The two spectral probability laws of $X_f$ under their respective $\varphi$ are tight and have uniformly integrable moments at each fixed order by (M5) at higher powers. Take weak limits and limits of the vacuum values, which are bounded by $\varphi(X)/c$. Every moment of the two laws agrees in the limit, even though the tests vary with the volume. By (M5) at arbitrarily large dyadic orders both limiting laws are supported on $[0,m_0]$, where $m_0$ denotes the reading at $z=0$. Indeed the mass above any larger threshold is bounded by the corresponding ratio to arbitrarily high powers. Polynomial approximation gives equality of the laws. Each limiting vacuum value carries mass at least $c$ in the common law, as seen on shrinking closed neighborhoods. There is only one such point because $2c>1$. This contradicts the discrepancy.

## 4. A simultaneous bound over all frequencies

The test in (M6) may be chosen as the positive or negative set of the difference. Thus each pair of vacuum sequences has vanishing $\ell^1$ distance uniformly. We need the stronger statement
$$
 \sum_\omega\sup_\rho |x_\omega^\rho-x_\omega^{\rho_*}|\to0,        \tag{M7}
$$
where $x_\omega$ denotes the entry at the singleton and $\rho_*$ is any reference extraction at that volume. Interchanging the sum and supremum would leave a gap. For example, among uniform laws on $d$ points with a different single point deleted, the largest pairwise distance goes to zero but the sum of pointwise ranges tends to one.

In the real Hilbert space of Hermitian blocks for $\rho_*$ with inner product $\varphi((UV+VU)/2)$, let $u_\omega=X_\omega$. By (M4) with $m=2$ their Gram matrix is the same in every extraction. Vacuum evaluation is bounded by $c^{-1/2}$ on each span in this norm. Consequently all the $x_\omega^\rho$ have representations $(v_\rho,u_\omega)$ on the reference space with $\|v_\rho\|\le c^{-1/2}$, by isometry on the span and Hilbert space duality.

Retain whole levels where the individual probability $p(e)\ge\eta$ and denote the orthogonal projection to these blocks by $P$. Its real dimension is at most $\eta^{-2}$. If $d_i$ are the diagonal entries of $X$ on the reference ranks, positivity and the Hilbert–Schmidt bound by the trace give
$$
 \sum_\omega\|(1-P)u_\omega\|
 \le \sum_{p_i<\eta}\sqrt{p_i}\,d_i
 \le \varphi(X^8)^{1/8}
       \Big(\sum_{p_i<\eta}p_i^{3/7}\Big)^{7/8}
 \le \varphi(X^8)^{1/8} K^{7/8}\eta^{1/12}.                       \tag{M8}
$$
Here the exponent is $(3/7-1/3)7/8=1/12$, and scalar Jensen in each eigenbasis bounds the diagonal eighth moments. The same bound without the small factor applies to the whole sum. All constants are uniform on a volume tail.

Take a finite $\epsilon$-net of the projected $Pv_\rho$, with centers chosen from that set. Its size is bounded independently of $k$ for fixed $\eta,\epsilon$ by packing disjoint balls of radius $\epsilon/2$ in the bounded Euclidean ball enlarged by that radius. For each $\rho$ choose a center indexed by $\rho_j$. Then
$$
 |x_\omega^\rho-x_\omega^{\rho_*}|\le
 \max_j |x_\omega^{\rho_j}-x_\omega^{\rho_*}|
       +\epsilon\|u_\omega\|+2c^{-1/2}\|(1-P)u_\omega\|.
$$
After summing over frequencies, the first term vanishes by (M6) at fixed net size bound. The other two terms are small by (M8), with **no** net cardinality multiplying the discarded tail. Let $\epsilon,\eta$ go to zero. This proves (M7).

## 5. Lattice representatives

Use a common reference extraction for each finite list of $d$ labels. For $\omega>0$ write $B_\omega^\rho$ for the Gram matrix of the actual buffered ground-source columns at absolute energy $\omega$, without a factor $p_0$. The pairwise tests in §1 give, by polarization and (M7),
$$
 E_{k,d}=\sum_{\omega>0}\epsilon_\omega\to0,\qquad
 \epsilon_\omega=\sup_\rho\|B_\omega^\rho-B_\omega^{\rho_*}\|_{\rm op}.
$$
This holds for each fixed $d$. All entries use the common countable union of the thermal frequency supports of the individual probes. By §3 the reference measures on positive energies approach the target weakly. Choose finitely many positive atoms $F$ omitting at most $1/k$ of the reference positive trace mass.

Apply the shrinking-window argument of §4 of the main proof to $V$ itself. For precision, fixed positive windows with thermal continuity endpoints have Gram limits along every extraction equal to the corresponding sums of $B_\omega^\rho$. On a fixed large volume the vacuum is separated from all other ranks since $p_1/p_0\le(1-c)/c<1$. The total centered Gram also converges along each extraction by the shorter-gap tail estimate. The unscaled ground measure is dominated by $1/c$ times the thermal measure. Thus shrinking each window onto its atom makes the remaining collar mass uniformly small over all extractions. A slow diagonal choice on the entire mesh tail gives window Grams $C_{\omega,N}$ with
$$
 \limsup_N\|C_{\omega,N}-B_\omega^{\rho_*}\|_{\rm op}\le\epsilon_\omega .
$$
The mass outside the retained windows has trace limsup at most $1/k+dE_{k,d}$, by comparing the excluded positive atoms in every extraction to the reference. Fixed windows containing the retained atoms satisfy that bound already, so the mesh cutoffs can enforce it along the diagonal as well.

Project the label space onto eigenvalues of $B=B_\omega^{\rho_*}$ strictly above $2\epsilon_\omega$, with projection $P$. Put $S=PBP$. Apply (11) in the main proof with $W_\omega$ the windowed $V$ and this $S$. In any limiting window Gram $C$, the discarded trace is at most $3d\epsilon_\omega$. On the retained space $\|PCP-S\|\le\epsilon_\omega$. The square roots differ in operator norm by at most $\sqrt{\epsilon_\omega}$, by bracketing each matrix above by the other plus $\epsilon_\omega I$ and using square-root monotonicity. Thus the squared Hilbert–Schmidt correction costs at most $4d\epsilon_\omega$ per window. The lost reference trace costs at most $2d\epsilon_\omega$. With the outside mass included, the total squared correction has mesh limsup at most $1/k+5d E_{k,d}$.

Each corrected window now has a fixed Gram and tends to a single positive energy, which gives the literal inner limits for all $na\to t\ge0$. The same slow list enlargement and short-translate approximation as in §§4–5 of the main proof apply, using the $1/c$ domination above. For enlargement one can choose a single extraction for every finite set currently under consideration. The weak convergence of any fixed entry in §3 is uniform over the choices, with empty padding at the vacuum end cancelling on the ground columns. This proves (4) of the main proof.

## 6. Scope and tests of necessity

Use $a=(\log 2)/N$, $M=kN$, $k\ge4$. The following examples concern abstract positive self-adjoint transfers. In each two-level copy use the slab $|1\rangle\langle0|$ of width zero and its adjoint. The continuum test is the visible two-level vacuum system of gap one, with buffer $b>0$. Fixed physical repetitions cluster there because its time semigroup tends to the vacuum projector. All fixed moments in (M3) thus have the required bounds.

**Nonvanishing excited weight.** Start with the visible gap-one system. Add $d$ identical copies, all shifted in energy by $\log_2(2d)/k$, with $d=1$ on even meshes and $d=8$ on odd meshes. Their aggregate period weight is $1/2$ times the original. Thus all normalized periodic readings of the allowed slabs agree with the visible readings, even at fixed volume for matching gaps. Here $p_0=2/[3(1+2^{-k})]\to 2/3$. The cube-root sum stays bounded and has two different cluster values, since its spectator factor is $(1+2^{-1/3}d^{2/3})/(3/2)^{1/3}$. Condition (1) of the main proof fails. Both the vacuum probability and the power sum tests in (M1) hold. The same spectator construction can be tensored with [the alternating-column example](example.md), preserving its failure of a literal inner limit before correction.

**Boundary obstruction.** Give system A gap $1$ and system B gap $1+2/k$. On even meshes use A at zero shift and two copies of B shifted by $1/k$. On odd meshes swap A and B. Since $2e^{-L_k/k}=1$, every periodic word built identically in the copies has the same trace in the two descriptions, up to ordinary time rounding. The same is true of the normalization. Every fixed experiment has the required mesh limit and the indicated outer target. Both give
$$
 p_0=(2+2^{-k}+2^{-k-2})^{-1}\longrightarrow 1/2.
$$
The cube-root sums are uniformly bounded by finite dimension. At a fixed $k$ the two nonvacuum spectra are
$$
 \{1/k,1,1+3/k\},\qquad \{1/k,1+2/k,1+1/k\}.
$$
Their only common point is $1/k$. Any orthogonal representatives with actual inner limits have bounded norms there by the time-zero limit. Extract limits of the finitely many spectral weights on each parity. Their Laplace transforms agree at every nonnegative time, so the common measure must be supported at $1/k$. The outer limit of its time pairings is constant if the norm limit exists. It cannot give the required nonzero multiple of $e^{-t}$. Even allowing vacuum leakage cannot fix this, since adding zero to the support still gives a constant outer limit.

This obstruction separates the abstract hypotheses. It makes no claim that such alternating copies occur in a Wilson model. The physical verification of (M1), the calibrated word inputs and phase selection on the YM-D15 family remain open.

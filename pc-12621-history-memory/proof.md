# Early differences after matching the end of a quantum history

## 1. Result and interpretation

**Partial result.** The asymptotic statements give neither a quantitative size of the early-distance effect nor a decay rate in the matched length $m$. They do not determine dependence on $D$, coupling or time step, or establish the more pronounced trend at larger $D$ in [Strasberg et al., Section V, Fig. 5](https://arxiv.org/abs/2601.19703). The finite conditional law and the asymptotic questions have different scopes in [PC-12621](https://openrsi.foundation/openrsi-physics/commons/p/PC-012621/). There are two different senses in which memory can be short. In a large class of fixed finite systems every fixed number of matched labels leaves a strictly detectable dependence on the fraction of earlier mismatches. Yet the effect is uniformly small once the matched suffix is sufficiently long. Even a monotone decay with distance at finite length depends on the sampling rule.

Use one fixed unitary $U=e^{-iH\Delta t}$ throughout. List the $N=L-1$ prior labels in chronological order as $(x,s)$ with $x$ of length $n=N-m$ and $s$ of length $m$. Hold the final label $f$ fixed. Multiply the prescribed projected propagators, including the first projection after one step and the final one. Write $P_s(x)$ for the rank-one projector of the normalized final vector, and
$$
 Z=\operatorname{tr}(P_s(x)P_s(y))=|\langle\psi(x,s;f),\psi(y,s;f)\rangle|^2 .
$$
The observable asked for is $\sqrt Z$. All sampling below starts with two independent histories and conditions on equal suffixes and $|x\oplus y|=d$. Alternatively, one can fix the common suffix itself. We specify when the distinction matters. For distinct histories take $d>0$.

* Section 2 gives the whole conditional law to arbitrary precision for **each** Hamiltonian, dimension and length, including nonuniform weights and zero histories. It also gives a finite test for how accurately a recent window suffices.
* Under uniform counting, at fixed dimension with the explicit dynamical assumptions in Section 3, for fixed $m$ and $d/n\to\alpha$ every moment has a convergent power series in $1-2\alpha$. The limiting mean of $Z$ decreases strictly on $[0,1/2]$. In particular the limit is 1 at one mismatch and strictly smaller at half the early positions. But for an increasing random common suffix even the worst shell mean tends to 1. The hypotheses hold for generic Hamiltonians in the sense detailed below.
* Section 5 treats independent uniform counts of ones followed by uniform sampling in each class. At half distance the limiting law agrees with the fair-bit law. At fixed positive distance a different mechanism selects nearly homogeneous histories. Section 6 gives an analytic sign reversal and Section 7 checks the two measures in a weakly coupled random-matrix model.

These are population statistics. A normalized history is counted once under uniform counting, however small its pre-normalization norm. Born weighting is a different experiment, covered by the finite formula. The word “chaotic” alone does not specify a measure on histories, a matrix ensemble or a joint limit of $D,L$. We make no uniform-in-dimension mixing assumption.

## 2. Exact finite answer

Assign nonnegative weights $w_s(x)$ to histories. Put the weight and projector equal to zero for a null history. For a prescribed suffix set all other weights to zero. Write $F_{s,r}=w_s P_s^{\otimes r}$ for $r\ge1$, and $F_{s,0}=w_s$. For $T\subseteq[n]$ let
$$
 \widehat F_{s,r}(T)=2^{-n}\sum_x(-1)^{\sum_{i\in T}x_i} F_{s,r}(x),\qquad
 W_{r,j}=\sum_s\sum_{|T|=j}\|\widehat F_{s,r}(T)\|_{\rm HS}^2 .
$$
Use the convention that out-of-range binomials vanish. Define
$$
 k_j(d)=\binom nd^{-1}\sum_{a=0}^d(-1)^a\binom ja\binom{n-j}{d-a}.
$$
Then the exact $r$th conditional moment of $Z$ is
$$
 M_r(d)=\frac{\sum_{j=0}^n W_{r,j} k_j(d)}
                   {\sum_{j=0}^n W_{0,j} k_j(d)}.                         \tag{1}
$$
A zero denominator means that the conditioning event has zero probability. Indeed, averaging translation by a uniform size-$d$ mask multiplies Walsh character $T$ by $k_{|T|}(d)$. Take its inner product against the same function, use Parseval and sum over suffixes. The Hilbert–Schmidt product of tensor powers gives $Z^r$. Dividing out the weight product gives (1). Thus one transform per suffix at each order suffices for **all** distances. For fixed order the transforms take $O(n 2^N D^{2r})$ arithmetic operations after forming the features, with no all-pairs Gram matrix.

For instance, put mass $\binom qj\sum_{i=0}^{q-j}(-1)^i\binom{q-j}i M_{j+i}(d)$ at $\sqrt{j/q}$ for $0\le j\le q$. These are the probabilities of $J=j$ when $J$ given $Z$ is binomial with parameters $q,Z$. Coupling to the true magnitude gives mean absolute error at most $(4q)^{-1/4}$ by conditional variance and $|\sqrt x-\sqrt y|\le\sqrt{|x-y|}$. For squared magnitude the bound is $1/(2\sqrt q)$. This gives a Wasserstein-1 error bound and allows comparison of two shells by adding the two errors. The moment formula is exact in real arithmetic. High-order alternating sums can be ill-conditioned.

**How recent is recent?** Suppose all histories are nonzero and uniformly weighted. Write $w_{r,j}=W_{r,j}/2^m$ with all suffixes included (omit the divisor for one prescribed suffix). The weights sum to one and the denominator in (1) cancels. For example $M_1(1)=1-2\sum_j j w_{1,j}/n$ for $n>0$. Including $d=0$, shell independence occurs precisely when all nonconstant levels vanish. For a comparison restricted to distinct pairs, use (1) at the required positive distances.

Retain the last $k$ of the early bits, and replace each projector by its conditional mean given these bits and $s$. Let $\Delta_k$ be the averaged squared Hilbert–Schmidt error, exactly the sum of discarded Walsh energies (sets meeting the older positions, order one). In every shell the resulting error in the mean of $Z$ is at most $\Delta_k$ by (1) and $|k_j(d)|\le1$. The expected absolute change of $Z$ is at most $2\sqrt{\Delta_k}$ by telescoping and Cauchy–Schwarz, since both marginals are uniform in every shell and both conditional means have norm at most one. In particular, discarding **all** early bits gives
$$
 0\le 1-M_1(d)\le 2\Delta_0,\qquad
 \Delta_0=1-\mathbb E_s\|\mathbb E_x P_s(x)\|_{\rm HS}^2 .                  \tag{2}
$$
This quantifies a sufficient suffix without any stochastic model for $H$.

## 3. A fixed-dimension theorem

Relabel so the smaller sector is 0, of dimension $a\ge2$, and the larger has dimension $b\ge a$. Write $U_{ij}=\Pi_i U|_{\mathcal H_j}$. Assume all histories under consideration are nonzero. At successive visits to 0 the matrices are
$$
 A=U_{00},\qquad B_j=U_{01}U_{11}^{j-1}U_{10}\quad(j\ge1),\qquad B_0=A .
$$
Assume all these matrices are invertible, $U_{11}$ is invertible, and $A$ has eigenvalues with pairwise distinct moduli with every entry of $B_1$ nonzero in an eigenbasis of $A$. In particular $U_{10}$ is injective. Every fixed continuation from a visit to 0 is injective by factoring into returns and a possible terminal excursion.

**Scope of the hypotheses.** These matrix conditions hold outside a countable union of proper real-analytic zero sets on Hermitian Hamiltonians, also on real symmetric ones, at any fixed nonzero time step. Sufficient tests are the simple spectrum of $A\otimes\overline A$, the full span of $A^i B_1 A^j$ for $0\le i,j<a$, and the determinants above. For the first two tests use the discriminant and the determinant of vectorized columns. Simplicity separates the squared moduli. In the eigenbasis the span test follows from two Vandermonde matrices when the entries are nonzero and fails if any entry vanishes.

To witness nonidentity, use $U=\exp(-ihH_*)$ for small $h$ with diagonal blocks of $H_*$ real diagonal with distinct entries, and real off-block $C$ of full row rank such that $G=CC^t$ has distinct diagonal entries and no zero entries. For example use a positive multiple of the all-ones matrix added to the identity, pad with zero columns and scale rows distinctly. Choose the smaller diagonal entries $d_i$ with distinct nonzero ordered differences, e.g. distinct powers of two. Diagonalizing $(A-I)/h$ gives eigenvectors tending to the coordinate vectors and eigenvalues of $A$ equal to $1-ihd_i-h^2(d_i^2+G_{ii})/2+O(h^3)$. Thus the diagonal products of eigenvalues with their conjugates separate at order two and off-diagonal products separate at order one. Each fixed $B_j$, $j>0$, equals $-h^2G+O_j(h^3)$. These witnesses suffice separately for every test.

This genericity includes open weak-coupling regions with absolutely continuous distributions. It does not certify any particular discrete sign draw. The nonzero-history condition is easy to keep separate. For a Haar start in a specified sector it holds generically almost surely. For each finite word, a witness with nonzero mapping from that sector is obtained in the same small-$h$ expansion, taking $C$ strictly positive. The leading product of the switches is nonzero. Countably many exceptional subspaces have probability zero. For eigenstate starts it suffices to check that every eigenvector has nonzero projections and survives to the first 0. In fact for any given finite word with path matrix $R$, the stack of $RU^i$, $0\le i<D$, has full column rank generically. For a witness take a simple diagonal $H_*$ perturbed by a small strictly positive off-block as above. Every eigenvector has nonzero components in both sectors and its large-sector component survives application of $C$ (by first-order perturbation for eigenvectors from the smaller sector, whose nonzero small component of the eigenvalue equation can also be used). To ensure the latter explicitly, take the two diagonal spectra in disjoint ordered intervals. Then the component in its original coordinate of $C$ times the first-order large-sector correction is a nonzero sum of same-sign terms. For eigenvectors from the larger sector the leading term is a nonzero column. At the first propagation $U$ acts by a phase. For small nonzero $h$ the projected vectors therefore survive the fixed word by invertible stays, injective terminal excursions and invertible returns, including the first switch to 0 if needed. The phases are distinct, so the stack has full rank by Vandermonde. This witnesses the nonvanishing of a minor. Take a countable intersection. None of the arguments requires randomizing $U$ at successive steps.

### 3.1. Forgetting the incoming vector

Here is the precise input from random products and the passage to a fixed chronological time. Let the earlier bits, read back from the end, be independent with probability $p$ of 1 in a compact subinterval of $(0,1)$. For each fixed terminal word $s,f$ there is a measurable rank-one projector $F_{s,p}$ on the infinite past such that
$$
 \mathbb E_p\|P_s(x)-F_{s,p}\|_{\rm HS}^2 \longrightarrow 0                 \tag{3}
$$
as $n\to\infty$, uniformly for these $p$. Here the length-$n$ history uses the most recent $n$ bits of the infinite past. Its initial state is as in the question. The law of $F_{s,p}$ is nonconstant.

Starting at a 0, the successive gaps read backwards give independent return matrices $B_j$ with probabilities $(1-p)p^j$. The newest matrix is leftmost. This semigroup and the one generated by its adjoints are strongly irreducible and proximal over the complex field. The largest-modulus eigenvalue of $A$ gives proximality. An invariant finite union of nonzero proper subspaces would have a permuted family of maximal-dimensional members, by invertibility and the fact that a vector space over an infinite field is not a finite union of proper subspaces. A power of $A$ would fix each, hence each would be coordinate in its eigenbasis. The entries of $B_1$ preclude such a permutation. For the adjoint use the dual eigenbasis.

We use the classical projective stationary-measure result stated in [Benoist and Quint, Remark 4.4](https://arxiv.org/abs/1603.09086). There is a unique stationary probability $\nu_p$ on complex lines, and the pushforwards by $G_l=B_{j_1}\cdots B_{j_l}$ converge almost surely to a point mass. The measure charges no proper projective subspace. Indeed if some subspace has positive mass, take the least such dimension and then maximal mass in it by compactness. Distinct maximizers intersect in zero measure, so there are finitely many. Stationarity makes every inverse generator permute them, a contradiction. The limit line has law $\nu_p$ by stationarity. The same statements hold for adjoints.

We give the uniformity details because the last return index is random. The probabilities depend continuously on $p$ in total variation on each compact interval, so uniqueness and compactness imply weak continuity of the stationary law. Identify lines with unit-trace projectors. The mean projector $Q_l$ of $(G_l)_*\nu_p$ is a bounded martingale, converging to a random projector $Q_\infty$. Its expected impurity
$$
 I_l(p)=\mathbb E[1-\operatorname{tr}(Q_l^2)]
       =\mathbb E\|Q_\infty-Q_l\|_{\rm HS}^2
$$
is continuous, decreases to zero and hence tends uniformly to zero by Dini's theorem. The martingale maximal inequality applied from $l$ onwards gives uniform convergence in probability of the entire tail to $Q_\infty$ (bound the expected squared maximal deviation from $Q_l$ by $4I_l$).

Consequently uniformly in these parameters and over the tail, $\sigma_2(G_l)/\sigma_1(G_l)$ tends to zero and the leading left line tends to $Q_\infty$ in probability. For the deterministic implication normalize operators to norm one. Along any convergent subsequence of operators and parameters, pushforwards converge to the pushforward by the limit operator, because its kernel has zero limiting measure. This follows also by deleting a small closed neighborhood of the kernel before taking limits. A rank-two or higher limit could not push the law to a point, since the preimage of a line would be proper. For a rank-one limit the leading left line is continuous and equals that point. This compactness argument proves the assertions, equally for adjoints.

Now prescribe two 0 endpoints a chronological distance $t$ apart with iid interior bits. A backward renewal hits the earlier endpoint with probability $1-p$, bounded away from zero. Given the hit the list of returns is reversible in order, since its probability before conditioning is a product of the gap probabilities. The number of returns tends to infinity in probability uniformly, by the binomial count of interior zeros. All preceding tail estimates therefore apply, with event probabilities at most enlarged by $1/(1-p)$. In particular the leading **right** line has vanishing probability of lying in an increasingly thin neighborhood of any prescribed orthogonal hyperplane, uniformly in the incoming unit vector. Indeed reverse the list and use the adjoint left-line result. The unconditioned adjoint limit gives uniformly vanishing masses of these neighborhoods by compactness, weak continuity and zero hyperplane mass. The same hit probability bound handles conditioning. On a projection of size at least $\eta>0$ onto the leading right line, the sine of the output angle from the leading left line is at most $\sigma_2/(\eta\sigma_1)$. First take $t$ large, then $\eta$ small. This proves uniform forgetting for incoming vectors independent of the interior, including arbitrary random ones conditional on the endpoints and the exterior.

For (3) take the latest 0 among the early bits and the earliest 0 in the length-$n$ sample. Their distances from the ends have uniform geometric tails. Condition on bounded end distances, the exterior bits and those two zeros. The interior is iid. The incoming vector is independent of it, the infinite-past line is the backward limit at the latest 0, and applying the remaining fixed terminal product is continuous on lines by injectivity. This gives (3) by removing the end-distance bounds and using boundedness. Conditional on the most recent early bit being 0 the limiting line before the fixed continuation has law $\nu_p$. Its image cannot be a point by injectivity and $a\ge2$. This proves nonconstancy. The construction uses the backward line as a measurable function of the bit sequence alone up to null sets, for example by taking a limit of top left projectors.

## 4. The shell limit and the suffix limit

For fair bits use $F_s=F_{s,1/2}$. Expand $F_s^{\otimes r}$ in the Walsh basis of finite subsets of the infinite past, label 1 being the most recent early bit. Let $c_{r,j}$ be its squared level-$j$ norm averaged over the $2^m$ choices of $s$, or for the prescribed $s$ alone. Then for each fixed $m$ and $r\ge1$,
$$
 \lim_{\substack{n\to\infty\\d/n\to\alpha}} M_r(d)
   =\sum_{j\ge0} c_{r,j}(1-2\alpha)^j,\qquad
 c_{r,j}\ge0,\qquad\sum_j c_{r,j}=1 .                                    \tag{4}
$$
Indeed (3) gives convergence in square mean of each fixed tensor power by telescoping. The summed absolute difference of the squared coefficients tends to zero by Parseval and Cauchy–Schwarz, embedding the finite cube at the recent end of the infinite one. For each fixed level the mask on its coordinates converges to independent flips of probability $\alpha$ by sampling without replacement. Use $|k_j|\le1$ and truncate the summable limiting tail. Equivalently take two infinite fair pasts coupled by these independent flips, with common suffix. Their limiting projectors give the law. Moment convergence gives weak convergence by compact support.

In particular $c_{1,0}<1$ by nonconstancy and strict convexity of the squared norm. The right side for $r=1$ is strictly decreasing on $[0,1/2]$. This distinguishes **positive** distances $1$ and $\lfloor n/2\rfloor$ for all sufficiently large $n$, even with any prescribed fixed common suffix. There is no assertion of monotonicity on $[1/2,1]$. The limit for $d=o(n)$ is the point mass at 1.

Conversely if the matched suffix length $m$ tends to infinity, with uniform random suffix content and any $n,d$, both marginals are uniform. Apply (3) with *no* prescribed suffix and approximate each final projector by the same length-$m$ restart from the given initial state using the common suffix and $f$. In a coupling to an infinite iid extension, the two marginal errors of lengths $n+m$ and $m$ against the infinite-past projector go to zero. The triangle inequality thus makes the expected squared difference between the two projectors tend to zero uniformly in $n,d$. This is $2(1-M_1(d))$. This last conclusion is averaged over common suffixes, with no claim for worst-case common words.

## 5. What changes when histories are sampled by their counts?

Take $w_s(x)=1/\binom{N}{|x|+|s|}$. This corresponds to choosing the count uniformly from 0 to $N$, then a word uniformly in its class. Here the suffix is matched and **averaged**. In the following comparisons $m$ is fixed.

**Central distance.** Under the assumptions of Section 3 the conditional law at $d=\lfloor n/2\rfloor$ has the same limit as (4) at $\alpha=1/2$. To prove it, draw independent uniform $p,q$ on $[0,1]$ and then two independent iid bit strings with these parameters. The beta integral gives exactly the count law. Write $u=p+q-2pq$. Conditioning on the shell weights $dp\,dq$ by
$$
 (1-u)^m\binom nd u^d(1-u)^{n-d}.                                     \tag{5}
$$
The density of $u$ before conditioning is $-\log |1-2u|$ on $(0,1)$, since $1-2u$ is the product of two independent uniform signed variables on $[-1,1]$.

Under (5), $\sqrt n(u-1/2)$ is tight and both $p,q$ converge in probability to $1/2$. Here are details for the singular density. The central binomial likelihood is bounded above by $C n^{-1/2}\exp(-c n(u-1/2)^2)$ and below by $c' n^{-1/2}$ within $1/\sqrt n$ of the center for large $n$, by factoring $(4u(1-u))^{\lfloor n/2\rfloor}$ and using the central binomial estimate. Integration on this interval gives a normalizer at least of order $(\log n)/n$, and the Gaussian tail after rescaling gives tightness. The contribution with $|1-2p|\ge\epsilon$ is $O_\epsilon(1/n)$ since the conditional density of $u$ given $p$ is bounded by $1/\epsilon$ there and the binomial likelihood integrates to $1/(n+1)$. Use symmetry for $q$.

Any fixed number of recent early pairs consequently converges to independent fair bits on both sides. Given the parameters and the distance, mismatch sites form a uniform mask. On mismatches the probability of $(1,0)$ is $p(1-q)/u$, and on matches the probability of $(1,1)$ is $pq/(1-u)$, with independent draws within the prescribed pattern. This also gives a fair common terminal suffix in the limit.

It remains to justify passage from finitely many sites to the quantum outputs. On $p,q\in[1/4,3/4]$ and $|u-1/2|\le M/\sqrt n$, the conditional law of either *entire* early string given the distance has density bounded by $C_M$ relative to its iid law at that parameter. Indeed the denominator is at least $c_M/\sqrt n$. Given the first string, the mismatch count is a sum of independent Bernoulli variables with parameters $q$ or $1-q$. Its largest atom is $O(1/\sqrt n)$ uniformly, by Fourier inversion and the modulus bound $(1-4q(1-q)\sin^2(t/2))^{n/2}$ on the characteristic function. The suffix constraint is independent given parameters. Apply (3) twice under the dominating iid law, once for the full early record and once for the last $k$ early sites restarted from the same initial state. By uniformity the expected difference is small for large $k,n\ge k$, for either side and every one of finitely many suffixes. Take $M$ large first. The fixed-$k$ paired convergence just proved, followed by $k\to\infty$, gives the claim.

**Fixed distance.** The number $i$ of common ones on the $N-d$ matching sites and the number $j$ of ones of the first word on the $d$ mismatches have joint weights proportional to
$$
 t_{i,j}=\frac{\binom{N-d}i\binom dj}{\binom N{i+j}\binom N{i+d-j}}.        \tag{6}
$$
Indeed the mask can be chosen in $\binom nd$ ways and the common ones may include suffix sites. For fixed $d$, asymptotically all the mass is on $i=0,N-d$, with $j$ uniform on $0,\ldots,d$ at either end. The two endpoint weights are each asymptotic to $d! N^{-d}$ for every $j$. For $i\le(N-d)/2$, canceling factorials in (6) gives
$$
 t_{i,j}\le C_d N^{-d}(i+d+1)^d/\binom{N-d}i .
$$
Indeed the ratio of each denominator binomial to $\binom{N-d}i$ is a falling factorial of $N$ of order $d$ divided by products of respectively $j,d-j$ or $d-j,j$ consecutive factors above $i,N-d-i$. The two products together have at most $d$ factors of each kind. Terms with $1\le i\le d+2$ sum to $O_d(N^{-d-1})$, and the rest up to halfway have binomial at least $\binom{N-d}{d+2}$, giving the same bound after summation. Complement both words for the other half.

For clarity, sufficient conditions for $Z\to1$ in probability in this regime are as follows. For each background bit $a'$ let $U_{a'a'}$ have a simple strictly dominant nonzero eigenvalue with right and left vectors $v,\ell$, $\ell^*v=1$. Require
$$
 \ell^*\Pi_{a'}U\Psi_0\ne0,\qquad
 \ell^* U_{a',1-a'}U_{1-a',a'}v\ne0,\qquad U_{f,a'}v\ne0 .
$$
Here “simple” includes algebraic simplicity. Given the endpoint event in (6), the finitely many mismatch locations are uniform among the early sites. Their pairwise spacings and distances from both ends tend to infinity in probability by a union bound. Each history is thus a long constant background interrupted by isolated single defects. Dividing each long run of stays by its leading eigenvalue to the appropriate power leaves a matrix converging to $v\ell^*$. The displayed conditions ensure that every limiting product is nonzero and that the two terminal lines coincide. This proves the assertion. The extra conditions apply only to this fixed-distance count conclusion.

## 6. Exact reversal for the same propagator

Here is a control example that needs no random matrices. In two equal two-dimensional sectors put
$$
 U=\operatorname{diag}(I,R_\theta)(R_\epsilon\otimes I),\qquad
 \cos(2\theta)=c=1/16 ,
$$
where $R$ is a real plane rotation, $0<\theta<\pi/4$ and $0<\epsilon<\pi/4$. Start in sector 0 with internal vector $(1,0)^t$, end in 0. This is a unitary with a Hermitian generator whose coupling can be made arbitrarily small by continuity of the principal logarithm near $\epsilon=0$. It is a structured control, with no claim of chaos. Each projected step rotates the internal line by $\theta$ exactly when the new label is 1. Hence $2Z-1=\cos(2\theta(2j-d))$. Under fair bits $j$ is binomial with parameter $1/2$, so its cosine mean is $c^d$. Under count sampling, (6) gives limiting cosine mean
$$
 \frac{1}{d+1}\sum_{j=0}^d \cos(2\theta(2j-d)).
$$
At $d=1$ both give $1/16$. At $d=4$ the first gives $1/65536$ and the second gives $781/4096$ by the double-angle formula. The two trends are opposite at arbitrarily large lengths. Equal distance alone also fails to specify the overlap, already at $d=2$ with $j=0,1$. For each sufficiently large fixed length the strict reversal persists on an open neighborhood by continuity, since every path used is nonzero. The neighborhood need not be uniform in length.

## 7. Finite checks and relation to the motivating work

[Strasberg, Schindler, Wang and Winter, Sections V A–B and Appendix C before Fig. 11](https://arxiv.org/abs/2601.19703) ask about a short memory and describe sampling a count and then a history. Our count sampling is an independent population idealization. We do not force two exceptional records into a finite list or reuse a truncated list across lengths. [Pilatowsky-Cameo et al.](https://arxiv.org/abs/2609.19254) study angular histories in another model. [Qian and Yu, PC-12620](https://github.com/QingyunQian/OpenProblemHunter/blob/ca528cb96510cc151972747d74f8605a7a94323f/problems/PC-012620-history-gram/proof.md) already distinguish equal distances via a weighted common-tail envelope for growing equal sector dimensions. Our question is the entire distribution conditional on a prescribed early distance and matched suffix, with a finite formula and a different, fixed-dimension long-time limit. No assertion of priority for the general warning about Hamming distance is intended.

The accompanying check.py specifies every seed and convention. Use $D_1=2D_0$, energies equally spaced from 0 to $b_*=1/2$ in both sectors, intersector entries independent signs times $\lambda=b_* /(15\sqrt D)$ and $\tau=b_* /(2\pi\lambda^2 D)$. For the sector start draw a complex Haar vector in sector 1 and take step $8\tau$. For the eigenstate example take the middle ordered eigenvector and step $\tau/2$. Keep the same Hamiltonian at both steps and end in 0. Normalize after each projection. These are illustrative finite examples, without invoking genericity for this discrete ensemble.

At $L=9,D=9$ direct ordered-pair summation checks all shells against (1) at orders one and two for both measures, and checks the sampler class weights. At $L=15,D=9,m=6$ a full transform of all 16,384 histories gives the following means of $Z$ at the sector start.

| sampling | one difference | four differences |
|---|---:|---:|
| fair bits | 0.76132 | 0.73227 |
| uniform count | 0.35874 | 0.58308 |

For illustration at $L=100,D=18$, sample 4096 independent pairs **within** each shell. Choose the mismatch mask uniformly. Split the $i$ matched ones of (6) between the suffix and the early matching sites hypergeometrically, choose sites uniformly within the classes and use the analogous unweighted combinatorial counts for fair bits. Values below are means of $Z$.

| start | law | $m$ | $d=1$ | $d=\lfloor n/2\rfloor$ |
|---|---|---:|---:|---:|
| sector | bits | 0 | .8038 | .2300 |
| sector | bits | 8 | .8296 | .4300 |
| sector | bits | 32 | .8922 | .7320 |
| sector | count | 0 | .5790 | .2402 |
| sector | count | 8 | .5582 | .4755 |
| sector | count | 32 | .5491 | .6850 |
| eigenstate | bits | 0 | .6811 | .1779 |
| eigenstate | bits | 8 | .7111 | .3519 |
| eigenstate | bits | 32 | .7834 | .6326 |
| eigenstate | count | 0 | .2337 | .1784 |
| eigenstate | count | 8 | .2421 | .2921 |
| eigenstate | count | 32 | .2601 | .3733 |

Under ideal independent sampling and exact arithmetic a union bound with Hoeffding gives probability at most $48\exp(-2\cdot4096\cdot0.033^2)<0.007$ that any of the 24 means differs from its population value by more than .033. This addresses sampling noise only. These floating-point examples are illustrative, with no interval certification or inference to other draws. The distribution formulas, limit results and analytic reversal are independent of the experiments.

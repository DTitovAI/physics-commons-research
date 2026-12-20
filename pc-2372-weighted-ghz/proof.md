# Exact GHZ conversion, mandatory senders and a gap for shorter protocols

Denis Titov · Independent researcher · [PC-2372](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2372)

## 1. Setting and answer

For $N\ge3$ consider the source and target
$$
 |\Psi\rangle=\sum_{i=1}^d\sqrt{\lambda_i}|i\rangle^{\otimes N},
 \qquad
 |\Phi\rangle=\sum_{i=1}^r\sqrt{p_i}|i\rangle_1 w_i,\qquad
 w_i=\bigotimes_{j=2}^N v_{ji}.
$$
Here $1\le r\le d$, the local input labels and the retained labels at site 1 are orthonormal, the $v_{ji}$ are unit vectors, and the weights are positive probability vectors. Use zero padding of $p$ to length $d$ for comparisons. Local output vectors can lie in the original spaces, enlarged by local ancillas if necessary. Assume either of the following.

* **O.** The $w_i$ are mutually orthogonal. Every local rank, even that of party 1, may decrease.
* **U.** $r=d$, the $w_i$ are linearly independent and the only product rays in their span are their own rays. Here the $w_i$ can overlap. One sufficient test is a grouping of sites $2,\ldots,N$ into two blocks with linearly independent columns in the first block and pairwise nonparallel columns in the second. Indeed applying dual functionals on the first block to any product in the span forces all contributing second-block vectors to be parallel. The full condition is also an algebraic existence test: search for a combination with at least two nonzero coefficients on which every single-site flattening has vanishing two-by-two minors.

Use the **sequential** convention of [#351](https://github.com/OpenRSI-Foundation/physics-commons/issues/351). Each step has one sender performing a local instrument and broadcasting its result. Count maximum depth. Arbitrary local channels without sending, including isometries, private memory, discarding and corrections driven by the public transcript, are free. The next sender and stopping rule are public-history functions. Informative silence or timing is a message. No prior shared quantum resource beyond the source is allowed. Concurrent broadcasts from several parties are counted separately.

**Theorem.** In either class the optimal finite-round heralded probability of producing the exact target is
$$
 P_*=\min_{\ell:\,\sum_{i=\ell}^d p_i^\downarrow>0}
 \frac{\sum_{i=\ell}^d\lambda_i^\downarrow}
      {\sum_{i=\ell}^d p_i^\downarrow}. \tag{1}
$$
In particular deterministic conversion is possible iff $\lambda\prec p$. In U the formula also bounds separable success operations and hence is optimal there even against that relaxation. The weights in U need not be Schmidt eigenvalues.

For a reachable target let $B$ be the set of $j>1$ with at least one nonorthogonal pair of local labels and $b=|B|$. The minimum deterministic depth is

* $b$ if $b>0$,
* zero if $b=0$ and $\lambda$ is a permutation of $p_{\rm positive}\otimes q$ for some probability vector $q$ with positive entries,
* one otherwise.

Each site in $B$ must send on almost every successful deterministic run. Section 4 gives an explicit fidelity gap even for approximate outputs when depth is less than $b$. The theorem does not decide arbitrary pure-state LOCC.

## 2. Weight accounting

For $s\in[0,1]$ the tail inequalities in (1) with multiplier $s$ are equivalent to
$$
 \lambda_i\ge\sum_\pi a_\pi p_{\pi(i)},\qquad
 a_\pi\ge0,\qquad\sum_\pi a_\pi=s. \tag{2}
$$
One direction follows by summing over the smallest source coordinates. Conversely the convex hull of the permutations of $sp$ plus the nonnegative orthant is closed. A separating linear functional bounded below there has nonnegative coefficients. The minimum dot product against permutations pairs its largest coefficients with the smallest entries. Writing the functional as a nonnegative combination of indicators of nested largest-coefficient sets gives precisely the tail tests. At $s=1$ all inequalities in (2) are equalities.

In O, the cut at the retained site gives (1) by the bipartite tail monotones of [Vidal](https://arxiv.org/abs/quant-ph/9902033). Directly, one minus the sum of the largest $\ell-1$ eigenvalues of a trace-one reduction is concave by the variational principle. At a local measurement the opposite side averages to its previous reduction, so the tail does not increase on average. Refine local operations into pure branches, including ancillary discards. On success every nonzero refined output is proportional to the desired pure state. Apply each tail and drop the nonnegative failure contribution.

In U, consider any separable trace-nonincreasing success map. For every product Kraus operator $K$ with $K\Psi=c\Phi\ne0$, the image has Schmidt rank $d$ across site 1. Hence the $d$ product images of the input labels on the remaining sites are independent and span the target support on those sites. They must agree projectively with the $w_i$ in some permutation $\pi$. Comparing coefficients in this basis gives
$$
 \lambda_i \|K |i\rangle^{\otimes N}\|^2=|c|^2 p_{\pi(i)}.
$$
Sum over nonzero success branches and use $\sum K^*K\preceq I$ to obtain (2) with $s$ the success probability. Zero-amplitude Kraus operators can only consume slack. A finite-dimensional separable map has a finite product representation by the convex cone of product Choi matrices. Finite-round LOCC success maps are separable, also for continuous instruments by integration and closedness in finite dimensions. This argument avoids interpreting $p$ as a spectrum in U.

## 3. Attainment in one pass through the nonorthogonal sites

Generation from a **uniform** GHZ source with a retained orthogonal label is already covered by [Cui, Helwig and Lo, Theorem 10](https://arxiv.org/pdf/0910.3295) at matching label count. Their construction replaces local families and corrects signs. A smaller retained count can first be reached by generalized Schmidt conversion. Here we merge the optimal stochastic weight adjustment for the weighted source with the first required local replacement, using a cyclic Fourier family. Section 4 proves optimality in the sequential convention for deterministic transformations.

For $b>0$ choose a first $j\in B$. Using (2), let $j$ measure with successful Kraus operators
$$
 M_{\pi,l}=\sqrt{a_\pi/d}\sum_{i:\,\pi(i)\le r}
 \sqrt{p_{\pi(i)}/\lambda_i}\,\omega^{li}
 |v_{j,\pi(i)}\rangle\langle i|,\qquad
 \omega=e^{2\pi i/d},\quad 0\le l<d.
$$
Here padded coordinates come after the positive coordinates. Fourier summation removes every off-diagonal term of the summed effect. Its diagonal entries on the input support are $\sum_\pi a_\pi p_{\pi(i)}/\lambda_i\le1$. Complete by a failure operator, with arbitrary completion outside the input support. At $s=1$ the complement has zero input probability.

Broadcast $(\pi,l)$. Every other party permutes its label to $\pi(i)$ and site 1 cancels the known phase $\omega^{l\pi^{-1}(k)}$ at new label $k$. Each remaining $j\in B$ now uses
$$
 M_l=r^{-1/2}\sum_{k=1}^r e^{2\pi i lk/r}|v_{jk}\rangle\langle k|,\qquad 0\le l<r,
$$
on the current support. Site 1 cancels each announced phase. Orthogonal families are installed freely. All branches have the desired normalized output and total success probability $s$. The retained label keeps the summands orthogonal during the procedure even in U. The protocol uses $b$ sequential broadcasts on success. The later measurements can also be performed in parallel if layers are counted instead.

For $b=0$ use the permutation instrument at site 1 alone, with coefficients $\sqrt{a_\pi p_{\pi(i)}/\lambda_i}$ mapping to orthogonal labels, with no Fourier randomization. This is the generalized Schmidt setting of [Xin and Duan](https://arxiv.org/abs/0707.1947). To decide zero communication, dilate the local channels isometrically. Purity forces the global vector to be the target times a pure environment. Across site 1 its positive Schmidt weights equal both $\lambda$ and $p_{\rm positive}\otimes q$ for the environment's positive weights $q$. Conversely such a factorization lets every party relabel its source indices as pairs, extract the desired generalized Schmidt factor and discard the remaining GHZ factor. This includes $r=1$.

## 4. Why no mandatory sender can be skipped

On any event specified by the public transcript on which $j$ never sends, tracing out $j$ leaves an unnormalized fully separable state on the other parties. Indeed, each operation at $j$ is then trace preserving after averaging private outcomes. Remove these operations from the reduced process. The other parties started with $\sum_i\lambda_i(|i\rangle\langle i|)^{\otimes(N-1)}$ and the selected transcript event acts by a separable map. Equivalently truncate the tree before every scheduled transmission by $j$ and label those nodes as failures. The surviving subprotocol has no sender $j$ at all. This argument preserves adaptive choices, includes hidden local memory, and uses only integrals of instrument kernels for continuous public outcomes. It never conditions on a specified zero-probability transcript.

For $j\in B$ pick indices $i\ne k$ with $\gamma=|\langle v_{ji},v_{jk}\rangle|>0$. Write $w_i=v_{ji}\otimes h_i$ and similarly for $k$. Then $a=|\langle h_i,h_k\rangle|<1$. In O it vanishes. In U parallel complementary products would give either dependent labels or a whole line of product rays. Normalize the projections of $h_k$ perpendicular to $h_i$ and $h_i$ perpendicular to $h_k$ as $u$ and $v$. In the partial transpose of the target reduction on the retained site, the compression to
$$
 |i\rangle u,\qquad |k\rangle v
$$
has zero diagonal and off-diagonal modulus
$$
 \delta_j=\sqrt{p_i p_k}\,\gamma(1-a^2)>0 .
$$
Thus the reduction is entangled. In an exact deterministic protocol a nonzero skipped-sender event would still have the pure target as normalized output, a contradiction.

More generally let $\delta=\min_{j\in B}\delta_j$ using one chosen pair per site. A protocol of depth less than $b$ always skips at least one required sender. Partition by the first skipped site in a fixed ordering. On each positive-probability event the reduced state is separable. A unit negative vector of the displayed compression defines a projector whose partial transpose has operator norm at most one by preservation of Hilbert–Schmidt norm. Its expectations on the target and the event reduction differ by at least $\delta_j$. Therefore the trace norm distance of the full states is at least $\delta_j$. Since the trace norm distance to a pure state is at most $2\sqrt{1-\langle\Phi|\rho|\Phi\rangle}$ (by a pure ensemble decomposition and concavity), averaging the event fidelities gives
$$
 \langle\Phi|\rho_{\rm out}|\Phi\rangle\le 1-\delta^2/4.
$$
The bound also applies to limits at that depth. It is not asserted optimal.

## 5. Separating examples

1. **All ranks decrease.** Take $d=5$, uniform $\lambda$, $r=4$, $p=(4,3,2,1)/10$. At each of sites 2 and 3 keep one of the two bits of $k-1$, a different bit at each site. The joint labels are orthogonal and the local ranks change from $(5,5,5)$ to $(4,2,2)$. Precisely two broadcasts are necessary and sufficient. Pair $(1,2)$ at site 2 and pair $(1,3)$ at site 3 give $\delta^2=0.08$, so depth one has squared fidelity at most $0.98$. In contrast, uniform four-label GHZ to uniform two-label GHZ on all sites costs zero by splitting a spare factor.
2. **All bipartitions pass but exact conversion fails.** Take $d=r=3$, $\lambda=(36,33,31)/100$, $p$ uniform, $w_i=u_i^{\otimes3}$ on three further parties, with $u_i=|0\rangle,|1\rangle,|+\rangle$ respectively, embedded in the original spaces. The squares $u_i^{\otimes2}$ are independent, so U applies. Across any nontrivial cut take the side without the retained label. For its $m=1,2,3$ sites the eigenvalues padded to length three are $(1+2^{(1-m)/2},1,1-2^{(1-m)/2})/3$ from the three-vector Gram. Every cut allows conversion by majorization. Yet the optimal success probability is exactly $93/100$ by (1), even for separable operations. With a uniform source conversion instead takes exactly three broadcasts.

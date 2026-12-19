# Learning an unknown bounded-degree Pauli interaction graph with logarithmically many copies in the system size

Denis Titov · Independent researcher · PC-13547

## 1. Statement and scope

Let $H=\sum_P h_P P$ be in the standard nonidentity tensor Pauli basis on $n$ labelled qubits. Each nonzero term has weight at most $k$, $|h_P|\le1$, and at most $\Delta$ nonzero terms touch any site. Only the bounds, the labels and $\beta>0$ are known. For fixed $k,\Delta,\beta$, independent copies of the thermal state $\omega=e^{-\beta H}/\operatorname{Tr}e^{-\beta H}$ suffice to return a list with

$$
 \Pr\{\operatorname{supp}\widehat h\subseteq\operatorname{supp} h,\quad
 \max_{1\le |P|\le k}|\widehat h_P-h_P|\le\epsilon\}\ge 1-\delta,
 \qquad
 N_{\rm copies}=O_{\beta,k,\Delta}(\epsilon^{-2}\log(2n/\delta)).
$$

Omitted coefficients are zero. Total processing is at most
$n^{O_{\beta,k,\Delta}(1)}\epsilon^{-2}\operatorname{polylog}(2n/(\epsilon\delta))$
for $0<\epsilon,\delta<1$, with the usual convention that logarithms in costs are at least one. There is no promise on the volume of graph balls. Each circuit acts on one copy with ancillas. We count the cost of generating and simulating **known trial interactions** as well as classical computation. Gates may connect arbitrary qubits. We need no physical access to evolution by the unknown $H$. The fixed temperature parameter is available to the required precision, as specified in Section 6.

The question of polynomial resources already has a proposed affirmative answer by [Liston](https://zenodo.org/records/23579855/files/gibbs-v1.0.pdf) with total coefficient error and product Pauli measurements. This manuscript gives a different proof and the displayed copy bound for the requested maximum error. It permits more general measurements within one copy. See [scope and prior work](review.md).

There are two issues when removing the supplied list in my [preceding work](https://github.com/OpenRSI-Foundation/physics-commons/issues/3412). First, a false candidate can introduce neighbors missing from a local truncation. We use a finite game to handle this without guessing the whole graph. Second, even with bounded-degree completions there can be polynomially many unrelated measurements. We estimate a common baseline at high precision and its local changes only at constant **relative scale in the stage radius**, including when a change itself vanishes.

## 2. Fixed tests

In bounds on a common dictionary use at most $3\Delta+1$ slots per site including a marked Pauli, so intersection degree $d=k(3\Delta+1)$ suffices. Zeros are allowed. This dictionary is a proof device, never the full list of possible strings. An empty class is trivial. For a trial $K$ and tensor Paulis $A,B$ define $\alpha_t^K A=e^{itK}Ae^{-itK}$, $g(z)=e^{-z^2}/\sqrt\pi$ and
$$
 S_K(A)=\omega(i[K,A]),\qquad
 R_K(A,B,c)=\int_{\mathbb R}\big[
 g(t-c)\omega((\alpha_t^K A)B)-g(t-c-i\beta)\omega(B\alpha_t^K A)
 \big]\,dt .
$$
Write $T_K$ for either test. They vanish at truth. The following uniform facts are proved in [Appendix A](resolution.md) and [Appendix B](measurement.md).

* There are constants $q\ge1,\gamma>0$ such that if $H,K$ on the common dictionary lie in the box, $\|K-H\|_{\rm coef,\infty}\le 2\eta$, $0<\eta\le1$, and a marked term $e$ differs by at least $\eta/4$, some test has $|T_K|\ge\gamma\eta$. Take all probes supported on the sites of the radius-$q$ ball of $e$ in the term intersection graph, with rational centers $p/l$, $|p|\le q$, $1\le l\le q$. This includes disconnected probe supports within the ball. The same constants work with arbitrary zero terms in the degree budget.
* For any fixed support size bound and these centers, the derivative of $T$ in coefficient directions with maximum norm one has modulus bounded by a constant $M$. Given $\tau>0$, truncating the interaction and direction to a sufficiently large **fixed** neighborhood of the support changes this derivative by at most $\tau$ uniformly, even for an arbitrary fixed input state. Use all terms reachable by at most $b$ successive incident-term steps from the probe sites, the first step including all terms touching them. Distances for this comparison use the **common** list, also when differentiating at zero. A direction zero on this neighborhood contributes at most $\tau$.

The linear scale, including as $\eta\to0$, is important. In the proof of the first fact, the small-perturbation case uses both stationarity and the differentiated thermal identity. Compactness alone for two separated interactions would not give this conclusion.

## 3. A finite game for one coordinate

Suppose $H^0$ is in the coefficient box, supported inside the true support, with error $\le\eta$. Initially take $H^0=0$, $\eta=1$. Until the estimates at this stage are complete keep this same $H^0$ for every root. For **every** possible marked Pauli $e$ of weight $1$ through $k$ use the following game. The algorithm evaluates the tree by finite existential and universal tests. It has no neighborhood oracle.

For each string $P$ use a grid in $[-1,1]\cap[h^0_P-\eta,h^0_P+\eta]$ of mesh at most $\rho\eta$ including both endpoints and $h^0_P$. The small dyadic constant $\rho$ is fixed below. A disclosed star is a complete list of at most $\Delta$ distinct incident string slots, with one grid coefficient per slot. Slots of value zero are allowed. A star must include every incident member of $\operatorname{supp}H^0$. Unlisted incident strings have value zero.

1. Put $Q_0=\operatorname{supp}e$ (sites). The responding player supplies stars on $Q_0$. This fixes a root value, including zero by omission.
2. For $i=0,\ldots,q-1$, include in $Q_{i+1}$ all of $Q_i$ and all sites of slots disclosed there. The querying player may add **any** at most $k\Delta |Q_i|$ more site labels to $Q_{i+1}$. The responder then supplies the stars of newly queried sites. Replies must be consistent throughout that path. In particular, slot membership and value must agree at every queried endpoint, and the union of disclosed slots has degree at most $\Delta$ per site, including the unqueried endpoints. An invalid reply loses.
3. Freeze $Q=Q_q$. Next take $b$ further rounds adding all sites of disclosed slots, with no discretionary additions. Require the same replies and consistency. At the leaf set $K$ to the values on all disclosed slots and use $H^0$ on all other strings.
4. Test all $A,B$ on $Q$ and the centers of Section 2, including the stationarity tests. The responder wins the leaf if all estimated moduli are at most $\gamma\eta/2$. A root reply wins if **for every** allowed addition there exists a consistent subsequent reply that wins recursively. Keep the value of $e$ in any winning initial reply. If none wins the algorithm can report failure.

Every valid leaf really defines a global candidate with at most $2\Delta$ slots per site. Use the union of disclosed slots and the old support. Nothing inserted by the completion alters a queried star. This bound holds even if undisclosed old edges at an unqueried site coexist with newly proposed edges. The global discrepancy from $H^0$ is at most $\eta$. The true support, candidate list and marked term together fit Section 2.

Each $|Q_{i+1}|\le(1+2k\Delta)|Q_i|$, so the bound $s=k(1+2k\Delta)^q$ on the number of test sites is independent of $b$ and $\eta$. Now fix $M\ge1$ for this $s$, choose $\rho M\le\gamma/16$, and choose $b$ with derivative tail at most $\gamma/16$ for unit directions. There is no circular choice of constants. All site sets, slot lists and grid choices in this fixed number of rounds can be enumerated in $n^{O(1)}$ time, including the full alternating tree. In particular we need not enumerate strategies as tables.

## 4. Why the quantifiers suffice

Assume simultaneous absolute test errors at most $\gamma\eta/8$ at this stage.

**Existence.** On every request give the true nonzero slots, rounding to the grid with the same choice on each occurrence. The slot is disclosed even if rounded to zero. The old support is included. All discretionary additions are harmless. Every true term reachable within $b$ steps of $Q$ is disclosed because of the extra rounds. The candidate has no additional slots outside truth except a possible zero marker. For this comparison use just the true list, without any artificial marker. In the inner $b$ steps around each probe the difference is at most $\rho\eta$. Elsewhere it is at most $\eta$. Integrating the derivative from $H$ to $K$ and splitting the direction into these two parts bounds each residual by $\gamma\eta/8$. Thus this strategy wins.

**Exclusion.** Given a winning strategy, follow one allowed branch by adding all sites of the true terms incident to $Q_i$ at every discretionary move. The cap permits this. At a queried site the final trial star is already determined when the next addition is made. By induction $Q_i$ contains all sites of every term within $i$ edges of the marker in the union of the true and the final candidate lists, with the marker adjoined. Indeed each next term meets a site already covered. True edges are followed by the discretionary move, trial edges by the mandatory move, and the marker contributes only its initial sites. Thus $Q$ includes the entire required witness set for this particular leaf, even if the two graphs have completely different neighbors. By the triangle inequality the candidate is within $2\eta$ of truth. If its root differs by $\eta/4$ or more, Section 2 contradicts winning the leaf. The root was fixed before these additions. The branch is used only to prove soundness.

Hence all selected coordinates have error below $\eta/4$. Set those with modulus at most $\eta/4$ to zero. The new vector lies in the box, has error at most $\eta/2$, and has support inside truth. If a structural check such as the degree bound fails one may abort to keep the resource bound unconditional. On success such an abort never occurs. Repeat for $J=\lceil\log_2(1/\epsilon)\rceil$ stages. The final support conclusion includes recovery of all strengths larger than $\epsilon$ in modulus.

## 5. Estimating every leaf from shared data

Condition on the old vector, using fresh copies. For each leaf write
$$
 T_K=T_{H^0} + (T_K-T_{H^0}).
$$
For the first term, [Appendix C](schedule.md) gives error $\gamma\eta/16$ simultaneously for all probes on at most $s$ arbitrary labels, using $O(\eta^{-2}\log(2n/p))$ copies at failure budget $p/2$. Merely coloring entire tests can lose a polynomial factor in $n$.

For the difference, use the same $b$-type derivative truncation on the **known** union of the old support and disclosed slots, enlarging the fixed radius until the tail is $\le\gamma/64$. This bounds the error of replacing the difference by the difference of the two truncated tests by $\gamma\eta/64$. The segment direction is $(K-H^0)/\eta$, of coefficient norm at most one. Both truncated observables are now on at most a fixed number $u$ of sites. Their operator difference has norm $O(\eta)$ by the operator version of the derivative estimate (Appendix B). After division by $\eta$ all Pauli coefficients are bounded by a fixed constant. There are at most $4^u$ of them.

Estimate **all** weight-at-most-$u$ Pauli expectations to small constant absolute error in $O(\log(2n/p))$ copies with failure budget $p/2$. On each copy measure independent uniformly random Pauli bases on the sites. For a word of weight $w$ use $3^w$ times the outcome product on a match and zero otherwise. This is unbiased and bounded, so Hoeffding and a union bound apply. Compute the truncated matrices on the fixed-size sets to absolute errors $O(\gamma\eta/4^u)$ with sufficiently small constants. One can diagonalize in principle, but no eigenvalue separation is needed. For example, integrate by the Gaussian transform on the finite commutator map $\mathcal L=[K,\cdot]$, using $e^{ic\mathcal L-\mathcal L^2/4}$ for the first kernel and $e^{(ic-\beta)\mathcal L-\mathcal L^2/4}$ for the shifted one, with $B$ multiplied on the specified side. The maps have bounded norm and power series with controlled remainder. Taking the constant accuracy small enough makes total error of the difference at most $\gamma\eta/16$. This calculation treats proposed edges between distant sites even if no old path joins them.

## 6. Resources

There are polynomially many leaves and bounded-size grids at each stage. All numerical comparisons can use guard bits, for example by making the above errors strictly smaller and budgeting slack within $\gamma\eta/8$. Rational dyadic grids have bit length polynomial in $\log(2/\eta)$ using fixed dyadic subdivisions of each interval. When the center lies near a box endpoint, subdivide each side of the center separately. Use a fixed computable $\beta$ available to $L$ bits in polynomial time in $L$, or the conventional real-parameter oracle at that precision. Only polynomially many bits in $\log(2n/(\epsilon\delta))$ are needed after the fixed preprocessing. This is not a uniform complexity claim in $\beta$. [Appendix A](resolution.md) describes how one can search for constants.

Give stage $j=0,\ldots,J-1$ failure probability $p_j=\delta 2^{j-J}$ and radius $\eta=2^{-j}$. Apply the conditional guarantees and a union bound. Summing $4^j(\log(2n/\delta)+(J-j)\log 2)$ proves the claimed copy bound. The same sum pays the processing costs in Appendix C and the polynomial enumeration, with the displayed polylogarithmic overhead. Constants and the exponent in $n$ can be extremely large.

For context the copy order in the small-error regime is already necessary for noninteracting qubits. For $k,\Delta\ge1$, take each field independently $\pm 2\epsilon$ on $Z$ with $0<\epsilon\le1/2$. The states commute, so measuring all classical labels contains at least as much information as any collective measurement. The two one-site laws have affinity $\operatorname{sech}(2\beta\epsilon)$. For $N$ copies their equal-prior error is at least $\operatorname{sech}(2\beta\epsilon)^{2N}/4$ by Cauchy–Schwarz applied to the square roots of the distributions. Independent priors and observations make the optimum probability of all signs correct the product of the one-site success probabilities. Requiring this to be $\ge1-\delta$ forces $N=\Omega_\beta(\epsilon^{-2}\log(n/\delta))$ for $0<\delta\le1/8$, using $\log\cosh x\le x^2/2$. Uniform coefficient recovery implies sign recovery. This lower bound concerns copies only.

# Measuring filtered tests on arbitrary sets of labels

Appendix C to [PC-13547](proof.md)

## Statement

Fix a known baseline $G$ in the degree and coefficient bounds. The probe sites need **not** be close in its graph. For all tensor Pauli pairs $A,B$ on at most $s$ sites in total and the fixed set of centers, the filtered tests at $G$ can be estimated simultaneously to additive error $\kappa\eta$ with failure probability at most $p$. Here $s,\kappa>0$ and the local model bounds are fixed. The cost is $O(\eta^{-2}\log(2n/p))$ copies and $n^{O(1)}\eta^{-2}\operatorname{polylog}(2n/(\eta p))$ total work. The state on the copies can be arbitrary.

For stationarity and the unevolved part use constant-weight Pauli sampling as in Section 5 of the main proof. The issue is the rest of the filtered integral. The essential feature of [Appendix B](measurement.md), equations (4)–(7), is an exact expansion into a bounded number **exponential in the shell index** of unitary words with individually small scalar weights. We show how to schedule their factors without paying a power of $n$ in copies.

## 1. Shared randomness and a local catalog

Fix $m\ge1$, the center $c$, and use the shell with $r=m-1$ in Appendix B. In one trial draw one time and one list of $m$ ordered uniform fractions by Appendix B, Section 3. Use these same numbers for **all** words in the trial. Enumerate, rather than randomly select, the two orderings and the expanded words. For a given pair $A,B$ the conditional integral estimator before measuring the words is a sum
$$
                       \sum_\lambda z_\lambda\,\omega(U_\lambda).
$$
The integration Jacobian, signs, phases, coefficients, and ratio of kernel to sampling density are all in $z_\lambda$. The sum of $|z_\lambda|$ for one test is bounded by $b_m$ in (7), enlarging constants if necessary. Indeed the word-count factor in that bound was the cost of choosing one word uniformly. The number of summands per test is at most $2L^m$. Identity probes with empty corrections need no scheduling.

Use the graph on **sites** where sites sharing a term of $G$ are adjacent. Its degree is bounded. Group the at most $s$ probe sites into components by joining pairs at distance at most $2m+2$ and taking transitive closure. For each component take as its region the union of the closed site balls of radius $m$ around its probe sites. Distinct regions are disjoint. Every term in the retained shells touching a given chain from $A$ has all its sites in one such region. A chain of $m$ terms can move at most $m$ site edges. All terms retained in any evolution therefore belong to single regions. Each unitary $U_\lambda$ factors into a tensor product of at most $s$ unitaries on these regions, each incorporating its share of the $A,B$ Paulis. Keep global scalar phases outside.

Call a recipe the component with its probe Paulis and a description of the local factor. Equal recipes are identified before scheduling. The following bound includes all possible distant partners of the component. The number of distinct recipes whose region contains any one given site is at most $E_0^{m+1}$ for a fixed $E_0$.

Here is a detailed counting argument. Every component whose region contains a specified site has its probe labels within distance $m+(s-1)(2m+2)$ of that site. There are at most exponentially many choices for these at most $s$ labels, including their local Paulis. For each such choice:

* The intersection shells retained through $m-1$ inside this region are determined by its own $A$ sites and $G$. A term reached through another component within the cutoff would put the two components within $2m+2$ of each other. The analogous statement holds for the shorter cutoff $m-2$. A component containing only $B$ sites has no local evolution terms unless connected to an $A$ site by the grouping rule.
* The marked term in (4) followed by the successive overlapping terms in (5) forms **one walk**. All are in one component. If here, there are at most exponentially many choices, from a starting ball of exponential size and a bounded number at each hop. All left and right choices contribute at most $2^m$. All lists in evolutions come from the local retained lists by the disjointness rule in (5), so no arbitrary subsets of a ball have to be recorded.
* If the walk is elsewhere, every walk Pauli restricts to identity here and every disjointness deletion in (5) leaves this local list unchanged. One can encode the remaining factor by the same sequence of operations with an external marker in place of the walk. There are only exponentially many choices. In particular no external labels or independently selected times occur.

This describes a concrete encoding. Order local labels canonically, store the component labels, Pauli data, ordering, the local walk or the external marker, and the commutator side bits. Compute all times from the common fractions. One may keep redundant encodings as long as a given local factor uses the same encoding for all external label choices with identical recorded data. An implementation by enumerating the polynomially many tests and deduplicating these encodings suffices. The bound also holds when some intermediate factors cancel and we retain their unsimplified instructions.

## 2. Random schedules and unbiased products

Join different recipes if their regions intersect. By the count and the volume bound this graph has maximum degree at most $D_m=C^{m+1}$, increasing a fixed integer $C\ge2$ as needed. Choose each vertex independently with probability $a=1/(2D_m)$, which can be dyadic by rounding $C$ to a power of two. Retain a vertex only if chosen and none of its neighbors is chosen. Implement all retained circuits on the same copy with separate controls.

For a word let $J$ be its set of recipes. The regions for this word are disjoint so $J$ is independent, $|J|\le s$. Its exact inclusion probability is
$$
     \pi_J=a^{|J|}(1-a)^{|\bigcup_{j\in J}N(j)|}
               \ \ge\ (4D_m)^{-s}.
$$
Indeed $|\bigcup N(j)|\le sD_m$ and $(1-a)^{D_m}\ge1/2$. Overlapping neighbor sets are counted only once. For an empty word set the estimator to one.

For every retained factor $U_j$ use a fresh $|+\rangle$ control, applying $U_j$ conditional on one. Choose $X$ or $Y$ independently and uniformly on each control. Return twice the outcome for $X$ and $2i$ times the outcome for $Y$, calling this number $Z_j$. Its first moment as an operator on the input is $U_j$, since the two quadratures give $(U_j+U_j^\dagger)/2$ and $(U_j-U_j^\dagger)/(2i)$. The moment operator of the product is the tensor product, **including for an entangled input**. Ignoring outcomes of the other retained circuits puts identity on those regions by trace preservation. Hence
$$
   \frac{{\bf1}\{J\ \text{retained}\}}{\pi_J}\prod_{j\in J} Z_j
$$
has conditional expectation $\omega(U_\lambda)$ and modulus at most $2^s(4D_m)^s$. This uses no independence of the observed outcomes on different regions. Correlations between estimators of different words on that copy also require no correction. The schedule is drawn independently of the times and the state.

Summing with $z_\lambda$ gives a shell estimator for each test with envelope
$$
        B_m=2^s(4D_m)^s b_m \le K_1 C_1^m m^{-m/2}.
$$
Taking expectation over the common time and fractions gives the desired shell. Use separate batches for the fixed finite set of centers.

## 3. Summation and precision

Give the local terms a fixed share of the error and failure probability. For $m\ge1$ assign $a_m=\kappa\eta\,2^{-m}/4$ and failure probability proportional to $p2^{-m}$. Round upper envelopes up by at most a fixed factor using computable dyadic majorants. Skip shells of envelope at most $a_m$. Only $O(1+\log(1/\eta))$ indices need consideration since $2^m B_m$ decays superexponentially and its explicit majorant is eventually decreasing. For each retained shell use
$$
 O\left((B_m/a_m)^2\,[\log(2n/p)+m]\right)
$$
fresh copies. Hoeffding on two components handles all $O((2n)^{O(s)})$ tests simultaneously, reserving half the allowance for implementation. The estimates for a given test use independent trials. Ignored tails and retained errors together are within the budget. The series $\sum_m b_m^2 E^m(1+m)$ converges for **every** fixed $E$, giving the claimed copies and paying also for any $\exp(O(m))$ processing factor.

For clarity about finite work, generate all words and the conflict graph even by pairwise comparison. This costs $n^{O(1)}\exp(O(m))$ elementary operations up to bit overhead. Each region and each local instruction list has size at most exponential in $m$, and a word uses $O(m+1)$ evolutions. The union sizes in $\pi_J$ can be computed exactly and the rational inverse probabilities have bit length at most $\exp(O(m))$. Use the simulation and rounding argument of Appendix B, Section 4, with the following allowances. The cutoff on $|t-c|$ can use $B_m$ in place of $b_m$. In one product there are at most $s$ measured factors. A uniform vector error $\xi$ per factor changes its expectation by at most $O_s(\xi)$ before inverse probability weighting, by telescoping on clean inputs. Distant nonselected outputs are ignored even for approximate local circuits. All scalar or combinatorial amplifications relative to the estimates of Appendix B are at most exponential in $m$ per test. With $L_*=1+m+\log(2n/\eta)$, choosing a sufficiently large constant times $L_*^2$ bits for continuous parameters still makes the aggregate bias per test less than half its allowance. This follows also by summing the at most $2L^m$ word errors with the above inverse probability bound. Clip individual real and imaginary estimators at twice the ideal envelope to accommodate finite rounding. Sample sums and probability arithmetic allow additional polynomial overhead in $\log(2n/(\eta p))$. Thus the same convergent series gives the total processing claim. No exponentially large matrix in the **volume** of a growing ball is ever formed.

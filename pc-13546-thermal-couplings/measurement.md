# Locality with a variance bound for each distance

Supplement to [the proof](proof.md). All constants may depend on the fixed family of probes. An exponential in the distance below always has a fixed base independent of the instance, accuracy and number of copies.

## 1. A stopped commutator expansion

Write $G=\sum_j g_jP_j$ with $|g_j|\le h$, $h\ge1$. For a fixed local norm-one Pauli $A$ let shell zero be the terms touching its support and shell $r$ the terms at intersection distance $r$ from shell zero. If shell zero is empty there is no correction. Define $G_r$ by retaining shells through $r$, $G_{-1}=0$. Let $E=d+1$, $s=\max(1,|\operatorname{supp} A| E)$, $D=2(E+1)(s+1)$. Shell $r$ has at most $s E^r$ terms and the retained list has size at most $D^{r+1}$.

For $m=r+1$ use the exact identity
$$
 \Delta_m(t)=\alpha_t^{G_r}A-\alpha_t^{G_{r-1}}A
 =\int_0^t \alpha_{t-u}^{G_r}\sum_{j\ \mathrm{in\ shell}\ r}
 i g_j [P_j,\alpha_u^{G_{r-1}}A]\,du. \tag{4}
$$
For finite $J=\sum_l j_l P_l$, let $J_{\perp P}$ keep terms with support disjoint from $P$, and $C_P(u)=[P,\alpha_u^J A]$. The inhomogeneous commutator equation gives
$$
 C_P(u)=\alpha_u^{J_{\perp P}}[P,A]
 +\int_0^u \alpha_{u-v}^{J_{\perp P}}\!
   \sum_{l:\,P_l\text{ meets }P} i j_l [P,C_{P_l}(v)]\,dv. \tag{5}
$$
Differentiate $C_P$. The disjoint terms give $i[J_{\perp P},C_P]$ exactly. The other terms are retained in the indicated order. All the $C$ on the right use the same $J$.

In (4) iterate (5) exactly $r$ times with $J=G_{r-1}$. The free term at each of those iterations is zero, since fewer than $r$ adjacency steps from shell $r$ cannot reach a term touching $A$. Leave the final commutator with the evolved $A$ intact before expanding all commutators into two products each. There is no infinite walk sum. At $r=0$ only (4) is used.

The ordered time domain has oriented volume $t^m/m!$, including negative $t$. The number of resulting words is at most $s E^{2r}2^m\le L^m$, $L=2(s+1)(E+1)^2$. Each has $m$ scalar coefficients and a phase. The rest is unitary, consisting of Paulis and at most $2(m+1)$ time evolutions by sublists on the retained ball. The sum of their absolute times is at most $2|t|$, by telescoping the ordered time increments. Consequently
$$
 \|\Delta_m(t)\|\le (Lh)^m |t|^m/m!,\qquad
 \|D\Delta_m(t)[V]\|\le (Lh)^m(2m+4D^m|t|)|t|^m/m!.\tag{6}
$$
Here $\|v\|_\infty\le2$. Differentiate the coefficient product without division, and differentiate each unitary by Duhamel with direction of norm at most $2D^m$. The list of terms is kept fixed even at zero coefficients.

## 2. Limits, generators and tails

On a compact time interval (6) beats every exponential in $m$. Dynamics on a local element is the norm limit of any exhaustion by finite lists, by comparison with the common inner shells. Extend to the norm completion by isometry. Multiplication and the group law pass to the limit, the latter by approximating the intermediate observable by a local one. This also proves strong continuity, uniformly on compact times for each fixed observable. On local inputs the generator identity follows by integrating $\alpha_u^G\partial_G A$ first at finite volume. Finite linear combinations handle arbitrary local matrices.

For clarity on boundary errors, for another bounded direction $V$ consider $A_r(u)=\alpha_u^{G_r} A$. A term of $V$ outside the retained ball can fail to commute with $A_r(u)$ only in shell $r+1$. It commutes with $A_{r-1}(u)$, so the norm of the whole omitted commutator is at most $4s E^{r+1}\|\Delta_{r+1}(u)\|$ for $\|v\|_\infty\le2$. This proves the stationarity passage of Section 4 of the proof. Moreover $\partial_V A_r(u)$ converges uniformly on compact intervals by summing the differences, bounded by $4D^{m+1}\|\Delta_m(u)\|$ at shell $m-1$. The limit is the generator of $\alpha^V$ applied to $\alpha_u^G A$. Indeed pass to the limit in
$$
 \alpha_z^V A_r(u)-A_r(u)=\int_0^z\alpha_y^V(\partial_V A_r(u))\,dy
$$
for real $z$, then differentiate at zero. Thus finite Duhamel differentiation gives in the limit
$$
 D(\alpha_t^G A)[V]=\int_0^t\alpha_{t-u}^G\partial_V(\alpha_u^G A)\,du.
$$
In this limit use the omitted-commutator bound just proved, uniform derivative convergence from (6), and isometry on the outer factor. When the two groups commute, the inner derivative is $\alpha_u^G\partial_V A$, giving the formula in Section 4.

For Gaussian integration of (6) a computable bound for the tail starting at $m_0$ follows by taking any $a>1$. Multiply each term by $a^m$ and sum with $x=a Lh|t|$. The sum of the two majorants is bounded by
$$
 (1+2x)e^x+4|t|e^{Dx}.
$$
Integrate this against $(1+e^{\beta^2})g(t-c)$ and multiply by $a^{-m_0}$. This bound can be rounded up using completion of squares. It proves both uniform differentiability under the integral and the arbitrary exponential rate used for the finite search. Stationarity has finite support outright.

## 3. A bounded random variable for a shell

Fix a trial interaction and a test (1). The base term with $A$ unevolved is the expectation of $AB-BA$ since the two kernel integrals equal one. It and $S$ can be measured as finite Pauli sums with bounded coefficients.

For shell $m$ draw $t$ with density $p_c(t)=\tfrac12 e^{-|t-c|}$ and use $m$ sorted independent uniform fractions of $t$ for the ordered integral. Choose uniformly one word in the finite enumeration (4)–(5), and uniformly one of the two orderings with $B$ in (1). Empty enumerations give zero. For the unitary word including $B$, estimate its complex expectation by measuring a control qubit in the $X$ or $Y$ basis after controlled application to the input copy with the control initialized in $|+\rangle$. Choose the basis with equal probability and multiply the outcome by $2$ or $2i$, respectively. This estimates the trace against the mixed input by linearity.

Multiply by the phase, coefficient product, $t^m/m!$, word count, factor two for the ordering, and the signed kernel divided by $p_c(t)$. The mean equals precisely the shell contribution. The same construction applies to an arbitrary reduced state. The modulus has a bound
$$
 b_m=K C^m m^{-m/2} \quad(m\ge1).\tag{7}
$$
Indeed the kernel ratio is at most $2e^{\beta^2+1/2}e^{-(t-c)^2/2}/\sqrt\pi$. Use $(t-c)^2\ge t^2/2-c^2$, maximize $|t|^m e^{-t^2/4}$ at $\sqrt{2m}$, and use $m!\ge(m/e)^m$. For example take $K\ge 8e^{\beta^2+1/2+c^2/2}$, $C\ge 4Lh$, rounded up. One can round each envelope upward to a power of two within a constant factor. Assign a fixed $b_0$ covering the base and local terms.

The factorial suppression in (7) is part of the sampled **scalar weight**. Estimating two full evolutions separately and subtracting would have order-one fluctuations at all distances.

## 4. Joint copy and processing budget

For target accuracy $\gamma\eta/8$ use allowances $a_m=\gamma\eta\,2^{-m}/32$ for $m\ge0$. Skip shells with $b_m\le a_m$. The ignored tail plus all retained allowances sum to at most $\gamma\eta/16$. Check finitely many indices, stopping as soon as $2^m b_m$ is below the cutoff and its upper envelope decreases thereafter. Only $m=O(1+\log(1/\eta))$ need consideration.

There are at most $F n$ root, candidate and probe combinations, for fixed $F$. For each retained combination and shell take
$$
 O\left((b_m/a_m)^2\,\log(8F n\,2^{m+1}/p)\right)
$$
samples, with a sufficiently large absolute multiplier. This absorbs ceilings. Apply Hoeffding separately to real and imaginary parts, reserving half the allowance for implementation errors, and sum failure probabilities over shells and combinations. Each fixed estimate uses distinct copies. The samples for distinct estimates need not be independent.

At fixed $m$ color the combinations to make circuit supports disjoint within each color. Supports lie in root balls of radius $m+O(1)$ in the term graph, including $B$ and the fixed candidate neighborhood. Include one additional adjacency when testing for overlap of qubits. Each combination conflicts with at most $C_0^{m+1}$ others for a fixed $C_0$. A greedy coloring obtained by bounded-radius exploration costs $n\exp(O(m+1))$ elementary operations. All measurements of a color take place on the same batch of copies, with disjoint private ancillas and independent random choices. Entanglement between the regions leaves each marginal unchanged by the other nonselective measurements. Sum over colors and $m$, using
$$
 \sum_{m\ge0} C_1^{m+1}4^m b_m^2(1+m)<\infty
 \qquad\text{for every fixed } C_1.
$$
This gives $O(\eta^{-2}\log(2n/p))$ copies. It also pays for any extra exponential-in-$m$ processing per measurement, times $n$ and the polylogarithmic factors below. Preparing local lists, assigning grid indices for each root, enumerating words, coloring and feeding the copies all fit this bound. Even if skipped indices up to the last retained one are scanned, their expensive graph work can be omitted.

## 5. Implementation details

Each unitary uses a known list of at most $D^m$ Pauli terms. For real times bounded by $T$ one can implement the controlled word to state-vector error $\xi$ on clean ancillas, uniformly on arbitrary inputs including purifications, in
$$
 \operatorname{poly}(D^m,m,1+T,\log(1/\xi),\log(2n))
$$
gates and classical construction work. Here is the implementation argument, following the [truncated Taylor simulation algorithm](https://arxiv.org/abs/1412.4687).

Split a time into intervals with length times the list coefficient one-norm at most $1/2$. A zero list is trivial. The Taylor polynomial for one interval has coefficient absolute sum at most $e^{1/2}<2$ when expanded into ordered products of unitary Paulis with phases. Pad the sum to exactly two by equally weighted opposite identities. Prepare an index with amplitudes given by square roots of these weights divided by two under the square root. Select the signed products and unprepare. The clean block $X$ of the resulting unitary $W$ is half the Taylor polynomial. With $\Pi$ the clean projection, the clean block of $-W(I-2\Pi)W^\dagger(I-2\Pi)W$ is $3X-4XX^\dagger X$, equal to the target if $X$ is half the exact unitary. A Taylor norm error $\nu$ therefore gives $O(\nu)$ block error and $O(\sqrt\nu)$ leakage in vector norm by unitarity. Taylor degree $O(1+\log(1/\nu))$ suffices. Take $\nu$ a sufficiently small constant times the squared desired word error divided by the squared number of segments, and use fresh ancillary space or telescope against the ideal clean inputs.

There is no enumeration of all Taylor monomials. Prepare the degree and padding register, then independent term labels conditional on the degree with probabilities proportional to absolute coefficients. Selection uses a loop over the list per factor. These finite preparations use polynomially many binary controlled rotations by recursive probability splits. Zero mass branches are skipped. Known phases are applied coherently including for an externally controlled simulation. Angles and weights can be approximated to the required inverse-exponential precision in their bit lengths by ordinary elementary arithmetic. One may use dyadic total probabilities before taking square roots, losing at most the square root of their total variation up to a constant. Standard [Solovay–Kitaev compilation](https://arxiv.org/abs/quant-ph/0505030) for inverse-closed universal gates incurs polylogarithmic overhead, with controlled rotations decomposed first into elementary rotations and entangling gates.

For explicit sampling precision let $L_* = 1+m+\log(2n/\eta)$. Discard outcomes $|t-c|>T_0$ with $T_0=O(L_*)$ large enough that $b_m e^{-T_0}<a_m/100$. Draw the sign and use $-\log U$ for an independent uniform $U$ in $(0,1)$. Rounding $U$ to a dyadic midpoint changes the discard decision on a set of probability at most twice the mesh. Above the cutoff the derivative of the logarithm costs at most $O(e^{T_0})$. Sorting time fractions is nonexpansive in maximum norm. Finite word choices can be rounded on a uniform mesh with total probability error at most the number of choices times the mesh. On the retained time interval the scalar factors and their one-sided first derivatives are bounded by $\exp(O(L_*^2))$ directly from the product formula, including factorials, phases and the kernel ratio. Evolution changes by at most the list one-norm times the time error per factor. Thus a sufficiently large constant times $L_*^2$ bits, with guard bits for intermediate arithmetic, makes the aggregate bias smaller than $a_m/2$, including gate errors (take $\xi\ll a_m/b_m$). Clip to a slightly enlarged envelope and use it in concentration. The number of bits for a running sample total can be kept independent of tiny $p$ by summing in a binary tree with amortized carries, or by using replicate averages of fixed accuracy and medians. For the latter, use blocks of $O((b_m/a_m)^2)$ samples with constant success probability above $3/4$ and take componentwise medians of $O(\log(8F n\,2^{m+1}/p))$ blocks. Linear-time selection suffices. Counts use the ordinary word model for indexing the input stream. These choices give the stated total processing bound.

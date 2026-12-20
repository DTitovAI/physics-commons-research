# Locality with a variance bound for each distance

Appendix B to [PC-13547](proof.md), adapted from my [earlier estimates](https://github.com/DTitovAI/physics-commons-research/blob/9f193f39e43d5191cf8f4f8f00d55798d4caf164/pc-13546-thermal-couplings/measurement.md). Equations (1)–(3) refer to [Appendix A](resolution.md). The disjoint measurements used here are scheduled in [Appendix C](schedule.md). All constants may depend on the fixed family of probes. An exponential in the distance below always has a fixed base independent of the instance, accuracy and number of copies.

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

## 4. Implementation details

Each unitary uses a known list of at most $D^m$ Pauli terms. For real times bounded by $T$ one can implement the controlled word to state-vector error $\xi$ on clean ancillas, uniformly on arbitrary inputs including purifications, in
$$
 \operatorname{poly}(D^m,m,1+T,\log(1/\xi),\log(2n))
$$
gates and classical construction work. Here is the implementation argument, following the [truncated Taylor simulation algorithm](https://arxiv.org/abs/1412.4687).

Split a time into intervals with length times the list coefficient one-norm at most $1/2$. A zero list is trivial. The Taylor polynomial for one interval has coefficient absolute sum at most $e^{1/2}<2$ when expanded into ordered products of unitary Paulis with phases. Pad the sum to exactly two by equally weighted opposite identities. Prepare an index with amplitudes given by square roots of these weights divided by two under the square root. Select the signed products and unprepare. The clean block $X$ of the resulting unitary $W$ is half the Taylor polynomial. With $\Pi$ the clean projection, the clean block of $-W(I-2\Pi)W^\dagger(I-2\Pi)W$ is $3X-4XX^\dagger X$, equal to the target if $X$ is half the exact unitary. A Taylor norm error $\nu$ therefore gives $O(\nu)$ block error and $O(\sqrt\nu)$ leakage in vector norm by unitarity. Taylor degree $O(1+\log(1/\nu))$ suffices. Take $\nu$ a sufficiently small constant times the squared desired word error divided by the squared number of segments, and use fresh ancillary space or telescope against the ideal clean inputs.

There is no enumeration of all Taylor monomials. Prepare the degree and padding register, then independent term labels conditional on the degree with probabilities proportional to absolute coefficients. Selection uses a loop over the list per factor. These finite preparations use polynomially many binary controlled rotations by recursive probability splits. Zero mass branches are skipped. Known phases are applied coherently including for an externally controlled simulation. Angles and weights can be approximated to the required inverse-exponential precision in their bit lengths by ordinary elementary arithmetic. One may use dyadic total probabilities before taking square roots, losing at most the square root of their total variation up to a constant. Decompose each control, including all relative phases, before compiling the fixed-dimensional elementary gates. For background see [Dawson and Nielsen](https://arxiv.org/abs/quant-ph/0505030). For the finite-precision running time use [van Melkebeek and Watson, Theorem 7](https://www.cs.memphis.edu/~twwtson1/papers/qts.pdf#page=25), as pointed out in [Huai-Ming Yu's review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3536). Fix a finite adjoint-closed universal set in each required constant dimension, with efficiently computable entries. For precision $\tau$ the theorem requires matrices of the target and generators to polynomially small error in $\tau$. With elementary data computed to that accuracy, deterministic compilation takes time polynomial in $\log(1/\tau)$. A compiled elementary gate can differ by a global phase. Applying another control to a circuit after discarding that phase would change relative phases. Here the compiled gates already include the controls, so the accumulated phase is global on the full register. With $G$ elementary gates take $\tau$ at most $\xi/(4\max(1,G))$ and telescope their errors after matching global phase. Use the remaining allowance for simulation and parameter rounding.

For explicit sampling precision let $L_* = 1+m+\log(2n/\eta)$. Discard outcomes $|t-c|>T_0$ with $T_0=O(L_*)$ large enough that $b_m e^{-T_0}<a_m/100$. Draw the sign and use $-\log U$ for an independent uniform $U$ in $(0,1)$. Rounding $U$ to a dyadic midpoint changes the discard decision on a set of probability at most twice the mesh. Above the cutoff the derivative of the logarithm costs at most $O(e^{T_0})$. Sorting time fractions is nonexpansive in maximum norm. Finite word choices can be rounded on a uniform mesh with total probability error at most the number of choices times the mesh. On the retained time interval the scalar factors and their one-sided first derivatives are bounded by $\exp(O(L_*^2))$ directly from the product formula, including factorials, phases and the kernel ratio. Evolution changes by at most the list one-norm times the time error per factor. Thus a sufficiently large constant times $L_*^2$ bits, with guard bits for intermediate arithmetic, makes the aggregate bias smaller than $a_m/2$, including gate errors (take $\xi\ll a_m/b_m$). Clip to a slightly enlarged envelope and use it in concentration. For arbitrary labels use the envelope $B_m$ and the precision allowances from [Appendix C, §3](schedule.md). In particular the sampling argument there uses Hoeffding directly. For the optional median-of-means implementation, let $\mathcal C$ be the fixed set of centers. A simultaneous family at one shell has at most
$$
 M_s=|\mathcal C|\sum_{j=0}^{\min(n,s)}\binom{n}{j}16^j
$$
tests. Choose a union of at most $s$ sites, with at most $4^2$ ordered Pauli pairs per site. For either real component of a retained test an average over $O((B_m/a_m)^2)$ independent copies has error below the sampling allowance with probability at least $3/4$ by the variance bound, increasing the absolute constant if necessary. Use independent blocks. A binomial tail bound on the number of bad blocks and a union bound over both components and all tests give $O(\log(8M_s 2^{m+1}/p))$ blocks for failure probability at most $p2^{-m-1}$. Dependence across tests in the same block is harmless. For fixed $s$ and centers the logarithm is $O_s(\log(2n/p)+m)$, as in Appendix C. Linear-time selection gives the componentwise medians. The same summable envelope pays for the advertised processing bound.

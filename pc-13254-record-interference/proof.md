# A sharp record, circuit and sample threshold for observing branch interference

Denis Titov · Independent researcher · [PC-13254](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13254)

## 1. Question and resource convention

For a closed chain of $N=n+1$ qubits take two pure branches $|A\rangle,|B\rangle$ with a perfectly distinguishing label at site zero, called the anchor. Their anchor states are $|0\rangle,|1\rangle$ respectively. The other $n$ sites are disjoint one-bit records. In a fixed local basis the recorded bit should be zero on branch $A$ and one on branch $B$. We compare
$$
\rho_{\rm c}=|\psi\rangle\langle\psi|,\quad
|\psi\rangle=(|A\rangle+|B\rangle)/\sqrt2,\qquad
\rho_{\rm m}=(|A\rangle\langle A|+|B\rangle\langle B|)/2 .
$$
The phase is known. The single-copy signal is the total variation distance of the two readout laws, equivalently the largest absolute difference of a test-event probability. For equal priors the success probability is $(1+\text{signal})/2$. Even an unrestricted single-copy measurement has signal at most $1/2$.

Inside each branch assume the classical errors in the specified record readings are $k$-wise independent Bernoulli variables of common parameter $0<p<1/2$. This means product marginals on every group of size at most $k$. We impose no tensor-product assumption on the branch wavefunctions. Perfect records are the $p=0$ special case. One can specify these assumptions by record measurements conditional on the branch. The exact asymptotic formulas refer to the exact marginal constraints.

**Evolution and readout.** Allow a nearest-neighbor unitary circuit on the open chain followed by a measurement on at most $\ell\ge1$ chosen sites. Count the natural evolution and active interrogation together when quoting an overall budget of $h$ layers of disjoint two-qubit gates and $g$ two-qubit gates in total. Single-site basis changes are free. Terminal sites and gate locations are chosen before the shot. An arbitrary joint terminal measurement is allowed for the upper bound. Our attaining circuits need just separate single-spin measurements with classical parity. We do not allow the detector to read arbitrarily many other sites for free. In particular a parallel measurement of every spin with unrestricted classical postprocessing is a different budget.

We prove a uniform obstruction for **every** evolution and detector within that budget, and a matching example for each budget. Thus this is the exact largest possible signal subject to the conditions, or equivalently the best universal guarantee of inaccessibility. A given fixed evolution need not attain the largest signal. Section 6 gives an exact test at each time for fixed local Clifford dynamics of a perfect-record state. Section 7 extends the obstruction to finite-time Hamiltonian evolution.

## 2. The finite threshold

Define
$$
s_*=\begin{cases}
\min(N,\ell), & h=0,\\
\min(N,\ell+g,2h\ell), & h\ge1,
\end{cases}
\qquad m=N-s_* .
\tag{1}
$$
Let $H_{0,k}=1$. For $m>0$ write $(i)_a=i(i-1)\cdots(i-a+1)$ with $(i)_0=1$ and define
$$
H_{m,k}(p)=\max_z\sum_{i=0}^m\sqrt{z_i z_{m-i}},\qquad
z_i\ge0,\quad \sum_i (i)_a z_i=(m)_a p^a\quad(0\le a\le\min(m,k)).
\tag{2}
$$
This is a finite optimization with linear constraints and two-by-two positive semidefinite blocks: replace each square root in the objective by $y_i$ and require the matrix with diagonal $z_i,z_{m-i}$ and off-diagonal $y_i$ to be positive semidefinite. The binomial law is feasible. Compactness gives attainment.

**Theorem 1.** The maximum single-copy signal is exactly $H_{m,k}(p)/2$. Therefore, for a desired success probability $1/2+\Delta$, no allowed experiment can reach it if $H_{m,k}(p)<4\Delta$, and some admissible instance reaches it if the inequality is reversed or an equality. For general fixed branch weights $w,1-w$ the signal formula is $\sqrt{w(1-w)}H_{m,k}(p)$.

**Backward support.** Propagate the terminal measurement support backwards. Each two-site gate adds at most one site. From an individual output the first layer reaches at most two neighboring sites, and at most one site is added at either end of their interval per earlier layer. The union of $\ell$ such cones has at most $s_*$ sites. If the anchor is missed, the signal vanishes. Otherwise omit exactly $m$ sites outside this cone, granting all other sites to the detector for an upper bound.

**Hidden records.** Expand the two pure branches in the measured basis of the omitted sites, with unnormalized remaining vectors $a_z,b_z$ at each hidden string $z$. Write $P_z=\|a_z\|^2$, $Q_z=\|b_z\|^2$. The reduced cross operator is $\sum_z |a_z\rangle\langle b_z|$, with trace norm at most $\sum_z\sqrt{P_z Q_z}$. The trace distance between coherent and mixed reduced states is at most half this number for balanced weights. This follows by the triangle inequality for the cross operator and its adjoint, with the factor $1/2$ in trace distance. The argument also works with disjoint record regions and local POVMs by a dilation of the hidden measurements.

The classical sum is jointly concave. Average over simultaneous permutations and then over the operation of exchanging branches and complementing every bit. The constraints survive, and the affinity cannot decrease. The resulting law on branch $A$ is uniform within each Hamming weight with masses $z_i$. On branch $B$ the masses are $z_{m-i}$. For exchangeable bits the factorial constraints (2) give the probability $p^a$ that any $a$ specified bits are errors. Inclusion-exclusion gives all product marginals of order at most $k$. The affinity is precisely (2).

**Attainment.** Choose accessible sites $0,\ldots,s_*-1$. On each accessible record use states $\sqrt{1-p}|0\rangle+\sqrt p|1\rangle$ and its bit flip. On the hidden sites take pure states with amplitudes $\sqrt{P_z}$ and $\sqrt{Q_z}$ for the exchangeable maximizing pair. Tensor the three factors (anchor, accessible records, hidden records) within each branch. This preserves the $k$-wise constraints even across the cut. Measuring the product of $X$ on the accessible interval exchanges its two branch vectors. Its expectation is $H_{m,k}$ on the coherent state and zero on the mixture. Its two-outcome signal is $H_{m,k}/2$.

To measure that product, partition the interval into $\min(\ell,s_*)$ contiguous blocks of length at most $2h$ for $h\ge1$. A length-$b$ block needs $b-1$ gates. Backwards from a central output $X$, spread first to an adjacent site, then expand at both ends by disjoint CNOTs, each with the already occupied endpoint as control. This takes $\lceil b/2\rceil$ layers for $b\ge2$, zero for $b=1$. Reverse the construction for the physical circuit. The blocks run in parallel with total cost at most $g$. The same measurement works directly for $h=0$. This proves the theorem.

For perfect records the signal is exactly zero until $s_*=N$, where its attainable value jumps to $1/2$. If all sites can be measured for free the jump occurs already at zero depth. At the opposite extreme a single detector must wait at least $\lceil N/2\rceil$ layers and use at least $N-1$ gates to have any chance on the perfect-record chain ($N\ge2$).

## 3. Why the joint quality of records matters

For $m\ge1$, write $b_p=2\sqrt{p(1-p)}$. Then
$$
H_{m,1}=b_p,\qquad H_{m,k}=b_p^m\quad(k\ge m).
\tag{3}
$$
The first upper bound follows by observing only one hidden bit, since coarse graining increases affinity. It is attained by hidden errors that are all equal. The second follows by multiplication. Thus equally reliable disjoint records may give no further suppression as their number increases, or an exponential suppression.

### Exact finite formula for pairwise independent errors

At $k=2$ and $m\ge1$ no matrix optimization is needed. Write $Y_0=m-2W$ with $W$ the hidden count. Put
$$
A=m(1-2p),\qquad B=A^2+4mp(1-p).
$$
These are the required first and second moments of $Y_0$ (the second is automatic when $m=1$). On the lattice $m\bmod 2,m\bmod 2+2,\ldots,m$, take $a,b$ immediately bracketing $\sqrt B$, taking just one node when it belongs to the lattice. Let $\nu_*$ be the law on those magnitudes with mean square $B$, with mass $(B-a^2)/(b^2-a^2)$ at $b$ for two nodes. Find the unique finite $t>0$ satisfying
$$
\mathbb E_{\nu_*}\frac{t y^2}{\sqrt{1+t^2y^2}}=A .
$$
Then the exact answer is
$$
H_{m,2}=\mathbb E_{\nu_*}(1+t^2y^2)^{-1/2}\le\sqrt{1-A^2/B}.
\tag{3a}
$$
In the one-node case the inequality is equality.

To prove this, let $\nu$ be the law of $|Y_0|$ and $d_y$ the conditional mean sign at magnitude $y$, zero at the origin. The constraints are $\mathbb E_\nu y d_y=A$ and $\mathbb E_\nu y^2=B$. The affinity equals $\mathbb E_\nu\sqrt{1-d_y^2}$. For every $t\ge0$,
$$
H\le\mathbb E_\nu\sqrt{1+t^2y^2}-t A
\le\mathbb E_{\nu_*}\sqrt{1+t^2y^2}-t A .
$$
The first inequality is the unit-circle support bound. For the second, interpolate the concave function $x\mapsto\sqrt{1+t^2x}$ linearly on the grid of squared magnitudes and apply Jensen. The same argument with $\sqrt x$ gives $\mathbb E_{\nu_*}y\ge\mathbb E_{\rm bin}|Y_0|>A$ since the binomial law gives both signs positive probability. The defining left side for $t$ increases strictly from zero to this larger value. Set $d_y=t y/\sqrt{1+t^2 y^2}$ on $\nu_*$. The two masses at $\pm y$ are $\nu_*(y)(1\pm d_y)/2$, merged at zero. This attains both bounds. Finally $A^2\le B\mathbb E_\nu d_y^2$ and Jensen give the displayed upper bound. The finite optimizer therefore uses at most four counts.

**Theorem 2.** For fixed $k\ge2$ put $r=\lfloor k/2\rfloor$. Define
$$
C_{2r}=r!\left(\frac{p(1-p)}{(1-2p)^2}\right)^r,\qquad
C_{2r+1}=\frac{p}{1-p}\,C_{2r}.
$$
At fixed $p\in(0,1/2)$,
$$
\boxed{\displaystyle H_{m,k}(p)=(2\sqrt{C_k}+o(1))\,m^{-r/2}.}
\tag{4}
$$
In particular the largest possible signal for pairwise independent errors is asymptotic to $\sqrt{p(1-p)}/[(1-2p)\sqrt m]$. Three-wise independence improves the constant. Four-wise independence changes the power. The limit is not asserted uniformly as $p$ approaches either endpoint or as $k$ increases.

### Upper bound

Let $W$ have mass vector $z$ in (2), let $\sigma=\sqrt{p(1-p)}$ and write
$$
Y=(W-mp)/(\sigma\sqrt m),\qquad
D=(1-2p)/\sigma,\quad E=p/\sigma.
$$
Its first $k$ moments equal the standardized binomial moments, which converge to standard normal moments at each fixed order. This follows by expanding powers of sums of centered independent bounded variables. Only index pairings contribute at leading order. In particular the moments used here stay bounded.

For the monic probabilists' Hermite polynomial $h_r$ we have $\int h_r^2\,d\gamma=r!$ for standard normal $\gamma$ by orthogonality. Hence
$$
\mathbb E h_r(Y)^2\to r!,\qquad
\mathbb E[(W/m)h_r(Y)^2]\to p\,r!\quad\text{if }k=2r+1 .
$$
For a fixed small $\delta>0$ let $B_\delta=\{|W/m-(1-p)|\le\delta\}$ and $A_\delta$ its reflection about $m/2$. They are disjoint if $2\delta<1-2p$. On $B_\delta$, $Y/\sqrt m\ge D-\delta/\sigma>0$. By monicity, $h_r(Y)^2\ge(1-o(1))m^r(D-\delta/\sigma)^{2r}$ there. In odd degree use the extra nonnegative factor $W/m\ge1-p-\delta$ on this set. It follows that
$$
\lim_{\delta\downarrow0}\limsup_{m\to\infty}
m^r\Pr_z(B_\delta)\le C_k
$$
uniformly over the admissible laws. On $A_\delta$ and $B_\delta$ the affinity is bounded by $2\sqrt{\Pr_z(B_\delta)}$ in total, by Cauchy–Schwarz. On the complement both the law and its reflection have mass $O_\delta(m^{-r})$ by the centered $2r$th moment. The contribution there is of that same order. This proves the upper half of (4).

### Matching construction on the integer lattice

Fix $0<\epsilon<1$ and take
$$
q=(1-\epsilon) C_k m^{-r},\qquad
s=0\ \text{for even }k,\qquad
s=q(D/E)^{2r+1}\ \text{for odd }k .
$$
For large $m$ these are positive or zero with $q+s<1$. Seek the standardized law of $Y$ as a mixture of
* a central law $Z$ with weight $1-q-s$,
* the reflected law $D\sqrt m-Z$ with weight $q$,
* a point at $-E\sqrt m$ with weight $s$.

These correspond exactly to count $W$, count $m-W$, and count zero in the three components, with the first count drawn from the central law on the standardized lattice. Let $b_j$ denote the standardized binomial moments. The required central moments $u_j$ are uniquely determined, starting with $u_0=1$, by
$$
(1-q-s)u_j+
q\sum_{i=0}^j {j\choose i}(D\sqrt m)^{j-i}(-1)^i u_i+
s(-E\sqrt m)^j=b_j,\qquad 1\le j\le k.
\tag{5}
$$
The coefficient of $u_j$ tends to one.

For $j<2r$ induction gives convergence to the normal moments since all corrections vanish. At $2r$ the reduction from the normal moment is $(1-\epsilon)r!$. In odd degree the combined even correction uses $1+D/E=(1-p)/p$. At $2r+1$ the order-$\sqrt m$ terms cancel by the choice of $s$. The only possible order-one interaction is proportional to $u_1$, which tends to zero. Higher-index terms vanish. Thus $u_{2r+1}\to0$ when required.

For clarity, the limiting moments are attained by $\epsilon\gamma+(1-\epsilon)\gamma_r$, where $\gamma_r$ is the $r$-point Gaussian quadrature measure for $\gamma$. Indeed the nodes are the distinct real zeros of $h_r$, and the quadrature is exact through degree $2r-1$. It gives zero on $h_r^2$, reducing the monic degree-$2r$ moment by $r!$. Both measures are symmetric. The quadrature facts also follow by dividing polynomials by $h_r$, integrating the remainder by Lagrange interpolation at the roots, and using exactness on squares of the cardinal polynomials to get positive weights. The sign-change argument for orthogonal polynomials gives $r$ distinct real roots, since otherwise multiplying by the product of the real sign-change factors of degree below $r$ contradicts orthogonality.

Replace $\gamma$ in the limiting mixture by its $(k+1)$-point Gaussian quadrature. Merge duplicate nodes. There are at least $k+1$ distinct nodes with positive weights. Round them to the nearest values of $(i-mp)/(\sigma\sqrt m)$ on the admissible integer lattice. For large $m$ they remain distinct and bounded. Hold the weights at all but $k+1$ nodes fixed and solve the Vandermonde system for the remaining weights to match (5) including degree zero. The matrices converge to an invertible matrix, and the target converges to the limiting moments. All weights therefore remain positive. This constructs an **exactly** $k$-wise independent error law in the sense of matching every marginal up to order $k$, with no divisibility assumption on $m$.

The central and reflected supports are disjoint for large $m$ and avoid the endpoints. Each central mass has a proportionally matched partner on the reflected support. The affinity is at least $2\sqrt{q(1-q-s)}$. Taking the lower limit and then $\epsilon\downarrow0$ completes (4).


## 4. How many preparations are necessary?

Take a fixed success target $1/2+\Delta$ with $0<\Delta<1/2$ for a test with equal priors. The experiment may use $K$ independent, identically prepared specimens of the unknown hypothesis. Each has its own budget. No joint gates between specimens before their respective terminal outputs are allowed. The universality bound below even permits a joint measurement of all the exposed outputs for preselected circuits.

**Theorem 3.** Under the conditions of Theorem 2 and for fixed $k,p,\Delta$, any achieving experiment needs $K=\Omega(m^r)$, and examples attain $K=O(m^r)$. Equivalently, with $K=o(m^r)$ every allowed signal tends to zero even using all the specimens. The threshold is a worst-case guarantee of inaccessibility. It does not assert that every branch pair becomes visible above it.

A single-copy trace-distance bound summed over copies would lose a square root. Instead use a hidden classifier. If the anchor is absent the two accessible states agree. Otherwise let an unobserved majority of the $m$ hidden record bits estimate the branch. Its mean error $e$ under the two conditional laws is $O(m^{-r})$ by the centered $2r$th moment and the fixed gap $1/2-p>0$. A fair tie coin or a fixed tie rule works.

Purify the accessible coherent state by keeping the hidden bits and appending the estimated branch label coherently on those bits. Purify the accessible mixture by appending the **true** branch label in the superposition. The overlap of these purifications is $1-e$. Indeed the terms with matching branch labels contribute the probabilities of correct classification, and cross terms between different branches vanish because the anchor is in the accessible set. For a randomized classifier retain its independent random seed as well. Thus the root fidelity of the accessible states is at least $1-e$. Multiplying purifications and using trace distance of pure states before discarding systems gives
$$
T_K\le\sqrt{1-\prod_{j=1}^K(1-e_j)^2}
\le\sqrt{2\sum_{j=1}^K e_j}.
\tag{6}
$$
This argument grants all sites in the backward cone for free. The final output is a channel of these sites because the Heisenberg pullback acts trivially on the rest. The same bound using a common worst-case error holds for adaptive choices based on earlier **classical** outcomes. Conditional affinity at each node is at least $1-e$ by Cauchy–Schwarz applied to measurement of the two purifications. Summing over the transcript tree multiplies the lower bounds, and classical TV is at most the square root of one minus squared affinity.

For the examples attaining (2), a parity measurement produces a bounded $\pm1$ observation of mean $H_{m,k}$ or zero. Threshold its empirical mean at $H_{m,k}/2$. Each error probability is at most $\exp(-K H_{m,k}^2/8)$ by Hoeffding. Equation (4) proves the upper cost. Thus $m\gg K^{1/r}$ is sufficient for uniform suppression. For $m\ll K^{1/r}$ there are instances with essentially perfect detection.

For the **positive square-root product states** of the attainment construction with fully independent errors one can say more. The accessible coherent and mixed states on a set containing the anchor reduce on a two-dimensional span to $(I+b_p^m X)/2$ and $I/2$, up to basis choice. The parity measurement achieves their optimal single-copy distinction and measuring it on each specimen is jointly optimal, since the two matrices commute. The affinity of the two binary laws is $(\sqrt{1+b_p^m}+\sqrt{1-b_p^m})/2=1-\Theta(b_p^{2m})$. Hence the fixed-confidence copy cost is $\Theta(b_p^{-2m})$ there. This last statement uses actual branch products. Independence of one measurement basis by itself was used for (3).

### Independent record readings need not give the product-state copy cost

Fix finite budgets $h,g,\ell$ independent of $N$, with $h,g\ge1$ and $\ell\ge2$. Suppose the error bits in the specified basis are fully independent within each branch, with parameter $p$. Allow general pure wavefunctions consistent with these statistics. Then the **smallest** copy cost among admissible instances for fixed nonzero advantage is
$$
\Theta_p(\sqrt m\,b_p^{-m}) ,
\tag{6a}
$$
where constants may also depend on the budgets and target advantage. This differs exponentially from the positive product example despite exactly the same single-copy optimum (3).

For necessity use the same purification argument. The majority error is bounded by the upper binomial tail from $\lceil m/2\rceil$. The ratios of successive terms there are at most $p/(1-p)<1$. Stirling's formula on the first term gives $e=O_p(b_p^m/\sqrt m)$. For sufficiency leave $M=N-2=m+O(1)$ hidden sites. Call the counts $\lfloor M/2\rfloor,\lceil M/2\rceil$ the central event $F$, counted only once for even $M$. Give these sites positive square-root amplitudes for the respective Bernoulli product laws with parameters $p$ and $1-p$. In each hidden basis component attach a visible record at site one. On branch $A$ it is
$$
u=\sqrt{1-p}|0\rangle+\sqrt p|1\rangle
\quad\text{off }F,\qquad
v=\sqrt{1-p}|0\rangle-\sqrt p|1\rangle
\quad\text{on }F .
$$
On branch $B$ use $Xu,Xv$ respectively. Include the perfect anchor as before. This is a pure state on each branch, and all record probabilities are exactly products, including the visible site. The hidden event is encoded solely by a relative phase.

Apply a CNOT from the anchor to site one. Measure the latter in the $u,u^\perp$ basis and the anchor in the $X$ basis. The flag $u^\perp$ occurs only on $F$, with the same probability $4p(1-p)\Pr(F)$ under either hypothesis. Here $\Pr(F)=\Theta_p(b_p^M/\sqrt M)$ by Stirling. Given the flag, the anchor has mean $X$ zero under the mixture. Under coherence the mean is the affinity of the two hidden laws conditional on $F$, equal to one for even $M$ and $b_p$ for odd $M$ by the two equal binomial coefficients. With a constant multiple of $1/\Pr(F)$ independent specimens we can obtain any fixed number of flags with arbitrarily high fixed probability. For example split into a fixed number of groups and use the first flag in each group, bounding an empty group of size $L$ by $\exp[-4Lp(1-p)\Pr(F)]$. The flagged samples then allow the required fixed advantage. This proves (6a). There is no requirement to measure any hidden site or to prepare the unknown state during the detector budget.

This example also explains why a uniform many-copy conclusion from simply squaring the single-copy distance can fail. The observer can identify rare trials with order-one conditional signal. For the phase of the fixed product example there is no such flag.

## 5. Time, imperfect assumptions and a boundary case

If natural evolution up to time $t$ is a depth-$t$ nearest-neighbor circuit using $g_t$ gates and the detector has depth $h'$ and gate allowance $g'$, use $h=t+h'$ and $g=g_t+g'$ in (1). There is a uniform obstruction throughout an interval when the bound at its largest budget is small. The attaining constructions of Theorem 1 can be split into evolution and detection when the corresponding layers and gate counts are available. For a *prescribed* evolution the upper bound is still valid and the lower example does not promise any particular decoding.

Small deviations can be treated quantitatively. For example the bound in (6) only uses a hidden classification error. If the conditional hidden counts have centered $2r$th moments at most $A m^r$ about their nominal branch means, each majority error is at most $A/(m^r(1/2-p)^{2r})$. If only an approximate record model is available within TV $\zeta$ per branch on a hidden set, each classifier error grows by at most $\zeta$. For the affinity bound use $\|\sqrt P-\sqrt{P'}\|_2\le\sqrt{2T(P,P')}$ and the triangle inequality, adding at most $2\sqrt{2\zeta}$ to the affinity. Small errors in each low-order marginal do not automatically give these bounds on the full law. At $p=1/2$ the records can carry no information and the obstruction need not hold. Neither the exponent nor the leading coefficient in (4) is intended at this endpoint.

### When only small groups of records have been tested

The finite-order crossover is stable in the following quantitative sense. Fix $k\ge2$, $r=\lfloor k/2\rfloor$, and $p$. Allow every marginal of at most $k$ error bits in each branch to differ in TV by at most $\epsilon$ from its product target. As $m$ grows, uniformly for sufficiently small $\epsilon\ge0$, the largest one-copy signal and the least allowed copy cost for fixed advantage scale respectively as
$$
\Theta_{k,p}\!\left(\sqrt{m^{-r}+\epsilon}\right),
\qquad \Theta_{k,p,\Delta}\!\left((m^{-r}+\epsilon)^{-1}\right).
\tag{6b}
$$
For the upper signal and lower cost bounds, expand the $2r$th power of the sum of centered error bits as a sum over ordered tuples. Each product has absolute value at most one and uses at most $2r$ sites, even with repetitions. The expectation therefore differs from the product-model value by at most $2\epsilon m^{2r}$ in total. The product value is $O_{k,p}(m^r)$. Use the majority estimate and (6) for one or several copies. This requires only low-order marginal tests.

For the matching orders the exact examples already supply the $m^{-r}$ term. To see the extra term, put $\lambda=\epsilon/(1+2k)$ and $p_0=(p-\lambda)/(1-2\lambda)$, taking $\lambda<\min(p,1/4)$. On the hidden sites mix the product laws of error rates $p_0,1-p_0$ in proportions $1-\lambda,\lambda$. Each error rate averaged over the mixture is exactly $p$. On $j\le k$ sites TV from the target is at most $\lambda+j|p_0-p|\le\epsilon$ by coupling. Take the visible errors independent of that mixture and exact. The two hidden record laws are reflected, hence the same two components with exchanged weights. Their affinity is at least $2\sqrt{\lambda(1-\lambda)}$ by discarding the component index. Use again pure square-root amplitudes and measure parity. Taking the better of these two constructions gives both orders in (6b). This places a precision requirement on attempts to infer persistent suppression from local record tests.

## 6. An exact gate cost for specified Clifford evolution

For this section use perfect records and branches $|0^N\rangle,|1^N\rangle$ initially. Let $U_t$ be any known Clifford acting before the detector. Only the active detector is charged here. It may use arbitrary nearest-neighbor two-qubit gates, depth $h$, free single-site unitaries, and at most $\ell$ final sites. Define
$$
G=\langle Z_0Z_1,\ldots,Z_{N-2}Z_{N-1}\rangle,\qquad
\mathcal X_t=\{U_t X^{\otimes N}g U_t^\dagger:g\in G\}.
$$
For a set $S$ on the line let $c_{h,\ell}(S)$ be the minimum of $\sum_j(|I_j|-1)$ over covers by at most $\ell$ disjoint integer intervals of length at most $\max(1,2h)$. Set it to infinity when no such cover exists. Minimize over all such covers, allowing gaps in $S$ inside a covering interval.

**Theorem 4.** The least number of active two-qubit gates for any positive signal is exactly
$$
g_*(t)=\min_{P\in\mathcal X_t} c_{h,\ell}(\operatorname{supp}P).
\tag{7}
$$
At that cost, if finite, signal $1/2$ is attainable. Thus for any prescribed sequence of times one can decide persistence throughout the interval by evaluating (7) at those times. The formula is finite, with no polynomial-time assertion about the coset minimization.

Indeed $\rho_{\rm c}-\rho_{\rm m}=2^{-N}\sum_{g\in G}X^{\otimes N}g$ initially. After $U_t$ only the displayed coset occurs. If no term is supported in the terminal backward cone, tracing out its complement kills every term. A cone from $a\le\ell$ actual terminal sites is the union of $a$ intervals of the indicated maximum length. It has at most $a+g$ sites. Partition that union into at most $a$ disjoint intervals of the same length bound by processing constituent intervals from left to right and trimming overlaps. If there are fewer than $a$ pieces, split until there are $a$, possible since the union contains the $a$ terminals. Their cost is at most $g$. This proves necessity even for a non-Clifford detector.

Conversely trim covering intervals to the first and last desired sites in each nonempty piece. Measure the relevant Pauli product on each piece using the central expansion of Section 2. To skip an interior site, when expanding backwards move its active $X$ to the next site using a SWAP instead of copying it with a CNOT. In detail, start a block of length at least two by copying to its central pair. Advance the two active ends toward the desired endpoints. At each advance, keep a copy at the old end exactly when that position belongs to the target. The two final endpoints must both be included by trimming. This uses $b-1$ gates in at most $\lceil b/2\rceil$ layers for a piece of length $b\ge2$. Single-site Clifford changes and an output sign implement the desired Pauli string. Its expectation is one in the evolved coherent state and zero in the mixture. This proves (7). For example if $U_t$ has already compressed the cat into one qubit, the required detector cost can be zero despite the initial $N$ records.

### Extension to arbitrary interaction graphs and prescribed schedules

On a graph let a forest grow backwards from the chosen terminal vertices. In each backwards layer choose disjoint allowed edges from already reached vertices to new vertices. Each edge counts once. Restrictions on the terminal set and on which edges are available in each layer can be imposed directly. Assume arbitrary two-site gates are permitted at the selected edges. Every actual cone is such a growth process, keeping just the gates that first add vertices. Conversely any such forest can be used to measure **any** Pauli string supported on a subset of its reached vertices with the same or smaller budget.

Indeed prune subtrees with no desired vertex. Put $X$ at each surviving terminal root, moving backwards. Copy to each child with a CNOT. At the last surviving child of an undesired parent use SWAP instead, moving the last copy off the parent. The matching constraint permits all these operations in their original layers. The resulting support is exactly the desired set. Free local changes of basis supply the Pauli types. Reverse the construction for the physical gates.

Consequently Theorem 1 holds with $s_*$ the largest size of a feasible forest including the anchor (if none exists the signal is zero). Equation (7) holds with $c$ the minimum number of forest edges reaching the indicated support. More generally, for an arbitrary known evolution put $\Delta_t=U_t(\rho_{\rm c}-\rho_{\rm m})U_t^\dagger$. The least cost for **any positive** signal is obtained by minimizing that forest cost over Pauli strings $P$ with $\operatorname{Tr}(\Delta_t P)\ne0$. Necessity follows by Pauli expansion of every pulled-back effect. Sufficiency follows by measuring $P$, giving signal $|\operatorname{Tr}(\Delta_t P)|/2$. For a general non-Clifford evolution a nonzero coefficient can be tiny. The criterion for positive signal alone then gives no fixed-accuracy guarantee.

## 7. Continuous local time

One extension does not require circuit time. Let $H(t)$ be a sum of nearest-neighbor bond terms on the open chain of norm at most $J$ per bond and arbitrary single-site terms. Use the single-site interaction picture and assume piecewise continuous bounded terms at finite volume. For an active detector alone let $S$ be its input cone of size $s$. Enlarge $S$ by distance $R$ on either side, to $S_R$. Put $m_R=N-|S_R|$. For balanced weights, every one-copy signal after physical time $t\ge0$ is bounded by
$$
\tfrac12 H_{m_R,k}(p)+8s\sum_{j>R}\frac{(6Jt)^j}{j!}.
\tag{8}
$$
If the anchor is outside $S_R$ replace the first term by zero.

For a direct check let $\tau_t$ be Heisenberg evolution, $B$ a unitary at a site outside $S_R$, and $C(X,t)$ the supremum of $\|[\tau_t(A),B]\|$ over contractions supported on $X$. Differentiating the commutator and using the Jacobi identity gives
$$
C(X,t)\le C(X,0)+2\sum_{e:e\cap X\ne\varnothing}\int_0^t J C(e,u)\,du.
$$
The homogeneous commutator with the evolved sum of terms touching $X$ integrates to an isometry in operator norm. The initial term is at most two times the hit indicator. On iteration, a first bond has at most $2s$ choices and each subsequent intersecting bond at most three. There are at most two final sites per last bond. Summing the commutator estimate over all sites outside $S_R$ therefore gives at most the second term of (8), since a path to one of them has length greater than $R$ and the iterated time integral is $t^j/j!$. The factorial bound also removes the iteration remainder.

Average the evolved test effect by independent single-site unitary conjugations outside $S_R$. This gives an effect supported in $S_R$. Telescoping these commuting averages costs at most the preceding sum of commutator norms. The trace norm of the global balanced difference is one, so the same error bounds the signal. Apply Section 2 on the enlarged set. For instance the tail is at most $8s\exp(6eJt-R)$, so an enlargement linear in time plus a logarithmic allowance suffices. This is a uniform sufficient condition. Sharpness of that continuous-time velocity is not claimed.

The hypotheses throughout concern restricted physical access. No fundamental nonunitarity, exact permanent loss in a finite closed system, or technology-independent value of a branching time is inferred.

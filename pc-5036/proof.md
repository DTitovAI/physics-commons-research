# Uniform right-hand-side addresses for one sparse positive definite system per size

**Denis Titov (DTitovAI) · PC-5036 · Conditional ensemble construction**

## 1. Statement

For security parameter $k$, there is a **fixed**, uniformly specified, real symmetric positive definite matrix $A_k$ of dimension $D=2^{\mathrm{poly}(k)}$ with constant row and column sparsity and condition number polynomial in $k$. A sample chooses independent fair bits $w$ of length $4k^4+2k$ and sets $b_w$ to the basis vector with address $(0,w,0\ldots0)$ in a fixed layout. This distribution is uniform on a specified coordinate subspace's **basis**, not Haar on that subspace or uniform over all $D$ addresses.

The output is the expectation $z_w$ of a fixed single-qubit Pauli $X$ in the normalized solution $A_k^{-1}b_w/\|A_k^{-1}b_w\|$. For every address $|z_w|>0.96$. The two signs are nearly balanced. A quantum linear solver estimates $z_w$ to additive error $1/4$ with probability at least $0.99$ in polynomial total cost in $k$. Under the following assumption no uniform classical randomized polynomial-time algorithm achieves success $1/2$ plus a non-negligible advantage for this tolerance over the uniform addresses. The same hardness applies just to finding the sign.

**Assumption.** No such classical algorithm factors $N=pq$ with non-negligible probability for distinct uniformly sampled $k$-bit primes $p,q\equiv3\bmod4$, conditioned on distinctness. Non-negligible means inverse polynomial along an infinite subsequence. This is an average-case hypothesis. Both sides get $k,w$, the same explicit uniform description of the fixed matrix, and may generate row and column lists. All preprocessing counts. No advice or state samples are supplied. The separation is conditional and super-polynomial in input length, with no quantitative exponential classical lower bound.

The signal survives arbitrary factor-two diagonal changes of each propagation penalty and mass within each of two branches, even if the weights do not commute with the gates. For the complexity statements require fixed uniformly efficient real weight access as specified below. Unit weights suffice. This is an engineered benchmark. It addresses the ensemble alternative, and leaves open a native scientific application.

## 2. A quantum-computable bit on uniform strings

Write $M=k^3$. Parse $w$ into $M$ pairs $(N_j,y_j)$ of independent $2k$-bit integers and one uniform $2k$-bit mask $r$. Call a pair valid if $N_j$ has the specified two-prime form and $y_j$ is the least residue of a square of a unit modulo $N_j$. Select the first valid pair. If none exists define $f(w)=0$. Otherwise take its unique root

$$
0<2x<N,\qquad x^2\equiv y\pmod N,\qquad (x/N)=+1
$$

with the Jacobi symbol, and set $f(w)=r\cdot\mathrm{bin}_{2k}(x)\pmod 2$. The four roots have independent prime-component signs. Flipping one sign changes the Jacobi symbol and flipping both negates the root, proving uniqueness.

By the prime number theorem in the fixed progression $3\bmod4$, there are $\Theta(2^k/k)$ candidate primes. Thus one slot has valid modulus with probability $\Theta(k^{-2})$. For such a modulus exactly $\varphi(N)/4=\Theta(2^{2k})$ possible words $y$ are valid. The no-valid-slot probability is $e^{-\Omega(k)}$. The mask makes the bit exactly balanced when there is a valid slot. Sampling $w$ involves neither prime generation nor hidden sampler coins.

A uniform polynomial quantum circuit $C$ computes $f$ with error at most $\epsilon=1/4096$ on **each** input. Use [quantum factoring](https://arxiv.org/abs/quant-ph/9508027) with amplified error below $\epsilon/(2M)$ per slot, handling zero and one separately. Verify the prime and size conditions, compute roots by exponentiation modulo each prime and combine by CRT, then evaluate the selection and parity reversibly. These operations take polynomial cost. Defer measurements and compile to real bounded-size gates, allowing the remaining error budget, by [real quantum universality](https://arxiv.org/abs/quant-ph/0301040). The circuit depends on $k$ only, with its input on data wires. No clean output workspace is needed. Define the exact real reflection $V=C^\dagger Z_{\rm out} C$ of this compiled circuit. For $s=|w,0\ldots0\rangle$, its spectral weight in eigenvalue $(-1)^{f(w)}$ is at least $1-\epsilon$.

## 3. Why the uniform predicate is hard on average

The canonical-root bit also occurs in [our PC-5035 submission #317](https://github.com/OpenRSI-Foundation/physics-commons/issues/317), where the input includes a specially sampled valid pair. Here the solver sees only independent fair address bits. We give the distributional step explicitly.

Suppose a classical bit predictor has advantage $\delta\ge1/\mathrm{poly}(k)$. Fix the entire list of pairs and average only over the mask and algorithm coins. On a set of lists of probability at least $\delta/2$ for large $k$, there is a first valid pair and the conditional advantage is at least $\delta/2$. This follows by bounding the advantage elsewhere by $\delta/2$ and discarding the negligible exceptional lists with no valid slot.

Given a factoring challenge $N$, sample a uniform unit $u$, form $y=u^2\bmod N$ and insert $(N,y)$ at a uniform slot $j$, filling every other slot with independent fair bits. Do **not** test whether any earlier slot is valid. Conditional on being valid, a uniform slot weights each admissible modulus proportionally to $\varphi(N)$ and then chooses a uniform unit square. The embedded pair instead has a uniform admissible modulus and the same conditional square law. Their probability ratio (embedded over conditional) is bounded below by an absolute constant, since the two primes have fixed bit length. For each $j$ the event “good list with first valid slot $j$” implies validity there. Conditioning just on validity of slot $j$ can only increase this event's probability. Summing the lower comparison over $j$ and paying $1/M$ for the guessed position yields probability $\Omega(\delta/M)$ of a good list with the challenge in its first valid slot.

On this event use the [Goldreich–Levin recovery argument](https://crypto.stanford.edu/pbc/notes/crypto/hardcore.html) on the final mask. For completeness let $n=2k$ and take the least $t$ with $K=2^t-1\ge8n/\delta^2$. Sample $t$ independent uniform masks. All their nonempty subset XORs $R_S$ are uniform and pairwise independent. Try all $2^t$ guesses for the inner products on the original masks. For each coordinate $i$, take a majority of predictions on $R_S\oplus e_i$ XOR the guessed subset parity, using fresh predictor coins. In the branch corresponding to the actual inner products, the correctness indicators are pairwise independent of one another for fixed $i$, with mean at least $1/2+\delta/2$. This analysis tracks the correct branch without conditioning the masks on its guesses. Chebyshev and a union bound give probability of any bit error at most $n/(K\delta^2)\le1/8$.

Test all recovered candidates $x'$ by taking $\gcd(x'-u,N)$. Given $N,y$, the original $u$ is uniform among four roots independently of the recovery procedure, which sees only the list and masks. The [Rabin argument](https://cseweb.ucsd.edu/~bsy/rabin_func.html) gives a proper factor with probability $1/2$ from the correct canonical root. This is a polynomial-time reduction with non-negligible success. An inverse-polynomial lower bound for the alleged advantage can be fixed along the offending subsequence. Uniform unit sampling by rejection can be capped with negligible failure.

## 4. Two cycles and a robust normalized readout

Pad a real elementary gate list of product $V$ to a power-of-two length $T\ge4$. For $\sigma=\pm1$ use the same list with the last gate multiplied by $\sigma$. Write its gates as $U_j^\sigma$, $0\le j<T$, with product in chronological action order $\sigma V$. On clock vectors $\xi=(\xi_j)$ with workspace-valued entries set

$$
(D_\sigma\xi)_{j+1}=\xi_{j+1}-U_j^\sigma\xi_j
\quad\text{(indices modulo }T\text{)},\quad
A_\sigma=D_\sigma^\dagger W_\sigma D_\sigma+\mu M_\sigma,
\quad c=1/64,\quad \mu=c/T^2.
$$

The diagonal entries of $W_\sigma,M_\sigma$ lie in $[1,2]$. Use any fixed uniform rule for them, for example 1 or 2 according to a fixed parity of the clock and work address. For the algorithm assume dyadic weights of polynomial bit length computable in polynomial time. Let $H$ denote a Hadamard on the branch qubit. The physical matrix and source are

$$
A_k=H\,\operatorname{diag}(A_+,A_-)\,H,\qquad
b_w=|0\rangle_{\rm branch}|0\rangle_{\rm clock}s.
$$

In the two branches the source is $b=|0\rangle_{\rm clock}s$ with equal amplitudes. Thus the normalized expectation of $X$ is the difference of squared branch norms divided by their sum. All eigenvalues lie in $[\mu,8+2\mu]$, since the clock shift with gates is orthogonal. The elementary gates have bounded row and column support. A constant number of sparse products and sums suffices for any row or column, with polynomial bit-precision cost. Even classical squared-entry sampling within a requested row or column can be implemented by listing it. There is no dense input oracle.

**Matching branch.** Let $P$ project onto the $+1$ eigenspace of $\sigma V$. Propagate $Ps$ along the clock starting at zero. This gives a closed vector $p$ with $D_\sigma p=0$, $\|p\|=\sqrt T\|Ps\|$, $\langle p,b\rangle=\|Ps\|^2$. Thus $\|A_\sigma p\|\le2\mu\sqrt T\|Ps\|$. In the matching branch $\sigma=(-1)^{f(w)}$, Cauchy–Schwarz applied to $\langle A_\sigma p,A_\sigma^{-1}b\rangle$ gives

$$
\|A_\sigma^{-1}b\|^2\ge(1-\epsilon)T^3/(4c^2).
$$

**Opposite branch.** Compare to $A^0=D_\sigma^\dagger D_\sigma+\mu I$. Inverse order and the eigenvalue floor imply

$$
\|A_\sigma^{-1}b\|^2\le\mu^{-1}\langle b,A_\sigma^{-1} b\rangle
\le\mu^{-1}\langle b,(A^0)^{-1} b\rangle.
$$

Undo the running product of the first $j$ gates at clock $j$. The reference form becomes the sum of squared ordinary differences with boundary twist $\sigma V$, plus the mass. It separates into periodic and antiperiodic sectors. For a unit source at zero in either sector, the diagonal inverse form is the supremum of the squared source overlap divided by the energy. In the antiperiodic sector telescoping over the cycle gives $4\|\xi_0\|^2\le T E_{\rm diff}$. In the periodic sector, averaging the comparison of $\xi_0$ to each $\xi_j$ gives

$$
\|\xi_0\|\le\|\xi\|/\sqrt T+\sqrt{T E_{\rm diff}}
\le\sqrt{T(1+1/c)(\mu\|\xi\|^2+E_{\rm diff})}.
$$

The periodic weight in the opposite branch is at most $\epsilon$. Therefore

$$
\|A_{-\mathrm{match}}^{-1} b\|^2
\le T^3\big[1/4+\epsilon(1+1/c)\big]/c.
$$

Only the reference form needed the sector decomposition. The two squared-norm coefficients are bounded below by $4095/4$ for the matching branch and above by $1089/64$ for the opposite one. Thus $(-1)^{f(w)}z_w\ge(65520-1089)/(65520+1089)>0.96$. One fixed measurement direction suffices. The classical reduction in `3 now applies to every estimator within the stated tolerance by taking its sign.

## 5. End-to-end cost and limitations

Preparing $b_w$ takes basis writes. The controlled shift with gates is an efficient unitary by multiplexing the polynomial gate list. The equal-weight difference of identity and shift block encodes $D_\sigma/2$. Diagonal controlled rotations encode $W_\sigma/2,M_\sigma/2$. Products using separate ancillas and a weighted selector for the sum give a block encoding of $B=A_k/\alpha$, $\alpha=8+2\mu$. Let $\eta=\mu/\alpha=\Omega(T^{-2})$.

Here is a direct, deliberately nonoptimal inverse implementation to make normalization explicit. Choose $R=\lceil10/\eta^2\rceil$. The polynomial

$$
p(B)=\frac1R B\sum_{j=0}^{R-1}(I-B^\dagger B)^j
$$

has a unit-scale block encoding. Indeed if $U$ encodes $B$ using zero ancillas and $P$ is the projector onto those zero ancillas, compress $U^\dagger(I-P)U$ to get $I-B^\dagger B$. Encode the middle projector by flagging the zero subspace with a fresh bit. Use fresh ancillas for the product and a uniform selector over $j<R$ for the average, implementing each step conditionally. All these circuits have polynomial size in $T,k$.

For each eigenvalue $x\in[\eta,1]$, $p(x)=[1-(1-x^2)^R]/(Rx)$. Hence the unnormalized vector differs from $B^{-1}b_w/R$ by relative norm at most $e^{-10}$. Its success amplitude is at least $(1-e^{-10})/R$, using $\|B^{-1}b_w\|\ge1$. Polynomial repetitions with a cap suffice to prepare a normalized solution sample. Inverse-polynomial synthesis precision suffices: take total block error below $10^{-4}/R$, dividing this tolerance by the gate count for individual approximations. The normalized state error is then below $0.001$ by the triangle inequality. A constant number of successful samples suffices for error $1/4$ with success at least $0.99$, for example 1000 independent $X$ measurements and a total preparation failure budget of $0.001$ by increasing the cap. This accounts for normalization, reading the observable and precision.

A classical solver may exploit **any** feature of the circuit or the distribution, including trying to factor directly. Exhaustive divisor search is an elementary exponential upper bound, and faster factoring methods need not be excluded. The assumption rules out polynomial-time success above the baseline even for algorithms that never form a linear-system iterate. No claim of optimality for an existing classical solver or of an unconditional lower bound is needed.

The distinction raised in [The Grand Challenge of Quantum Applications, p. 7](https://arxiv.org/abs/2511.09124) matters here. Reductions from factoring are engineered and do not by themselves identify a native practical application. The additions here are uniform fair-bit addressing of one fixed sparse SPD system, a constant normalized solution signal, and a uniform factor-two stability theorem for the specified coefficients. The clock and linear-system paradigm has precedents in [sparse matrix complexity](https://arxiv.org/abs/quant-ph/0606229), [HHL](https://arxiv.org/abs/0811.3171) and [matrix functions](https://arxiv.org/abs/2410.13937). No claim of a first factoring reduction is intended.

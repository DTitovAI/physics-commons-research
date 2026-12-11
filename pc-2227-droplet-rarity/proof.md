# Two rates for atypical energies after a spin-chain droplet quench

## Result and comparison

Consider the periodic spin-1/2 chain below, of length $L$, in the sector with $m=\lfloor L/2\rfloor$ occupied sites. The preparation is a product of spins in the occupation basis. It is spatially inhomogeneous and the Hamiltonian is invariant under translation by one site. Fix the energy window $|E|\le L^{2/3}$. Call an energy atypical if its eigenstate expectation of the specified norm-one local observable differs by at least $1/4$ from the uniform shell mean. The observable is scalar when compressed to any fixed energy. Count states with multiplicity for the shell fraction. Use distinct-energy projectors for the diagonal probabilities and effective dimension.

Let $D$ be the number of states in the window, $A_L$ the atypical fraction and $W_A$ the atypical probability in the normalized, shell-projected preparation. The following limits hold along **all** integer lengths:
\[
 L^{-1}\log D\to\log 2,\qquad
 L^{-1}\log A_L\to -I(d),\qquad
 L^{-2}\log W_A\to-d^2/4=-36/625,\qquad d=12/25.
\]
Here $I(d)=\sup_t\{td-\int_0^{2\pi}\log\cosh(t\sin u)\,du/(2\pi)\}$. Its value is approximately $0.2675334$ and it is rigorously at least $0.260064$. The initial shell weight tends to one. Thus the first probability decays exponentially in length, while the second decays exponentially in its square.

Along odd primes the shell effective dimension grouped by distinct energies satisfies $\log D_{\rm eff}/L\to1/2$. More generally, for every sufficiently large prime-power length $L=p^k$ with $p\ge11$, including arbitrarily high powers,
\[
 D_{\rm eff}\ge D\,e^{-0.258 L},\qquad A_L\le e^{-0.260 L}.
\]
The initial expectation tends to one after shell projection. The microcanonical value tends to zero.

Kangqiao Liu previously gave an affirmative existence construction with two spins per cell, uniform supported spectral weights, and a zero-momentum shell at every sufficiently large length. The contribution here concerns the nonuniform weights of a one-site chain, their distinct speed of decay on the very same atypical set, the exact two rate functions, and a bound allowing degenerate energies. The results are for an integrable, density-dressed model. The registered milestone concerns an all-up product state in a different tilted-field Ising Hamiltonian. [Earlier submission and review](https://github.com/OpenRSI-Foundation/physics-commons/issues/493). [Earlier proof](https://github.com/KangqiaoLiu/physics-commons-solutions/blob/462f3945440573537702c0fd8519b898c19d9563/PC-2227/proof.md). [Earlier XX supplement](https://github.com/KangqiaoLiu/physics-commons-solutions/blob/462f3945440573537702c0fd8519b898c19d9563/PC-2227/supplement/xx_average.md).

## Chain, observable and degeneracies

Number the sites modulo $L$. Let $T_x=|01\rangle\langle10|_{x,x+1}$, $n_x=|1\rangle\langle1|_x$, $\phi=\arctan\pi$, and set
\[
 H_0=\sum_x(e^{i\phi}T_x+e^{-i\phi}T_x^\dagger),\qquad
 j_x=(e^{i\phi}T_x-e^{-i\phi}T_x^\dagger)/i.
\]
Use $H=UH_0U^\dagger$ with $U=\prod_x\exp(i\lambda n_x n_{x+1})$, for instance $\lambda=\pi/3$. The gates commute and can be applied in at most three layers. A hop from $x$ to $x+1$ acquires the occupation-dependent factor $\exp(i\lambda(n_{x+2}-n_{x-1}))$. The interactions have range bounded by four consecutive sites with couplings independent of size. The sector fixes total number only. No momentum projection of the initial state is needed. Start from $|1^m0^{L-m}\rangle$, which $U$ multiplies by a phase. Use bond $x=0$ in the occupied block with
\[
 O_x=U\left(n_x+n_{x+1}-1+(25/48)j_x\right)U^\dagger .
\]
The number term has eigenvalues $-1,1$ on the empty and doubly occupied bond. The current term acts only on the single-occupancy block and has operator norm one before its prefactor. Hence $\|O_x\|=1$ and the initial expectation is one for $m\ge2$.

In the fixed-number sector the Jordan–Wigner Fourier modes form the grid $k=(2\pi l+\pi\mathbf1_{m\ {\rm even}})/L$, $0\le l<L$. To see the boundary twist, move a particle across the seam in an ordered fermionic configuration. Passing the other $m-1$ particles gives the factor $(-1)^{m-1}$. Use one-particle amplitudes $L^{-1/2}e^{-ikx}$. For a subset $K$ of $m$ modes, put $S_s(K)=\sum_{k\in K}e^{isk}$. Then
\[
 E_K=2\Re(e^{i\phi} S_1),\qquad
 J_K=2\Im(e^{i\phi} S_1)/L,\qquad
 (O_x)_{KK}=2m/L-1+(25/48)J_K.
\]
All real and imaginary parts of $S_1$ are algebraic. Equal energies imply equal complex $S_1$, since the equation for the difference is $\Re\Delta S_1=\pi\Im\Delta S_1$. In particular all one-particle energies are distinct and an arbitrary many-body degeneracy has a common $J_K$. The undressed local observable is a constant plus one-body terms. Its only possible off-diagonal matrix elements connect configurations differing by a single particle move, which changes energy. Compression of $O_x$ to a degenerate eigenspace is therefore scalar in any basis.

For prime $L$, after removing the common grid rotation, equal $S_1$ gives a polynomial with coefficients in $\{-1,0,1\}$ of degree at most $L-1$ vanishing on a primitive $L$-th root. It must be a constant multiple of $1+z+\cdots+z^{L-1}$. Equal cardinalities make that multiple zero. For general $L$, let $\varphi(L)$ be Euler's totient. Once the occupations at indices $\varphi(L),\ldots,L-1$ have been specified, the first $\varphi(L)$ are determined by $S_1$ because the first $\varphi(L)$ powers are linearly independent over the rationals. Each energy therefore has multiplicity at most $2^{L-\varphi(L)}$.

## Shell dimension and the counting rate

Temporarily occupy each grid mode independently with probability $1/2$, writing $X_k$ for its occupation. Conditioning on $\sum X_k=m$ gives the uniform number sector, at a cost $O(\sqrt L)$ in probability bounds by the central binomial estimate. For $u_k=k+\phi$, the variables $E$ and $LJ$ respectively equal $\sum_k(2X_k-1)\cos u_k$ and $\sum_k(2X_k-1)\sin u_k$. The trigonometric sums without occupations vanish. The full-sector exponential moment for $E$ before conditioning is bounded by $\exp(t^2 L/4)$, since $\log\cosh x\le x^2/2$ and $\sum\cos^2 u_k=L/2$ for $L>2$. The shell complement has conditional probability at most $O(\sqrt L)\exp(-L^{1/3})$. Thus $D=(1-o(1))\binom{L}{m}$. The uniform-sector current mean is zero, and $|J|\le2$, so the shell current mean $\bar J=o(1)$. Atypicality amounts exactly to $|J-\bar J|\ge d$.

For $S=LJ$, the normalized log moment under independent fair occupations converges to $\Lambda(t)=\int\log\cosh(t\sin u)\,du/(2\pi)$. Markov's inequality on the two tails, and the subexponential cost of conditioning on number and shell, give $\limsup L^{-1}\log A_L\le-I(d)$. We give the lower bound to account for the narrow shell and the exact number constraint. Fix $d<b<2/\pi$. There is a unique $t>0$ with $\Lambda'(t)=b$, by strict convexity and $\lim_{t\to\infty}\Lambda'(t)=\int|\sin u|\,du/(2\pi)=2/\pi$. Tilt the independent occupations to probabilities $(1+\tanh(t\sin u_k))/2$. Riemann sums of the smooth periodic functions give means $L/2+O(1)$ for the number, $O(1)$ for energy (the integrand $\cos u\tanh(t\sin u)$ has integral zero), and $bL+O(1)$ for $S$. All three variances are $O(L)$. With probability tending to one all three totals lie within $2L^{3/5}$ of their desired means. The density of the tilted law relative to the original law is $\exp(tS-\sum_k\log\cosh(t\sin u_k))$. These configurations thus have fair probability at least $\exp(-L I(b)-o(L))$.

Correct each configuration to number $m$ by flipping at most $3L^{3/5}$ bits in a fixed order. The energy and $S$ each change by $O(L^{3/5})$. For sufficiently large $L$ all images are in the shell and $J-\bar J>d$. Any image has at most $\sum_{j\le3L^{3/5}}\binom Lj=\exp(o(L))$ preimages. Uniform configurations before conditioning have equal mass, so the required lower bound follows by letting $b\downarrow d$ and using continuity of $I$ there.

For an elementary certificate, $\tanh x\le x$ implies $\tanh x\ge x-x^3/3$ by integration of the derivative on $x\ge0$. For $0\le x\le6/5$ the latter lower bound is positive away from zero. Squaring and integrating twice yields $\log\cosh x\le x^2/2-x^4/12+x^6/45$. Evenness gives the same bound for negative $x$ in range. Use $t=6/5$ and the means $1/2,3/8,5/16$ of $\sin^2,\sin^4,\sin^6$. Then $I(d)\ge td-t^2/4+t^4/32-t^6/144=0.260064$.

## Spectral weights, shell projection and effective dimension

The consecutive occupied sites give a Fourier minor with consecutive rows, so the unprojected momentum probabilities are
\[
 p_K=L^{-m}\prod_{i<j\in K}|e^{ik_i}-e^{ik_j}|^2 .
\]
Their sum is one by unitarity. Their collision sum over **configurations** is
\[
 C_L=\sum_K p_K^2=\frac{(2m)!}{m!\,2^m L^m}.
\]
Indeed duplicate indices have zero weight. Replace unordered configurations by $m$ independent grid sums divided by $m!$. The fourth power of the Vandermonde is $\prod_{i\ne j}(1-z_i/z_j)^2$ on the circle. The largest absolute exponent in one variable is $2(m-1)<L$, so grid averaging selects just the constant term. Dyson's identity evaluates it as $(2m)!/2^m$. This unprojected identity is known from XX-chain inverse participation ratios. Stirling's formula gives $L^{-1}\log C_L\to-1/2$. [Tsukerman](https://arxiv.org/abs/1611.01806). [Dyson identity, Theorem 1.1](https://www.combinatorics.org/ojs/index.php/eljc/article/download/v15i1r36/pdf/).

For $0<r<1$, $|1-re^{iu}|^2=(1-r)^2+r|1-e^{iu}|^2$. Applying this inequality to each pair and expanding the absolutely convergent logarithm of $1-re^{iu}$ gives
\[
 \log p_K\le-m\log L-m\log(1-r)-\tbinom m2\log r-
              \sum_{s\ge1}r^s |S_s|^2/s.
\]
Take $r=1-1/L$. The first two terms cancel and the third is $O(L)$. Outside the shell, $|S_1|> L^{2/3}/2$, so the total weight there is at most $\exp[-(1-1/L)L^{4/3}/4+O(L)]$, even after multiplying by $2^L$. Denote the shell weight by $W$. Projecting and normalizing changes the initial expectation of a norm-one observable by at most $2\sqrt{1-W}$. The shell collision sum over configurations differs from $C_L$ by at most $1-W$, negligible even relative to $C_L$.

For distinct-energy projectors one must sum probabilities *before* squaring. The grouped shell collision sum before normalization is at most $2^{L-\varphi(L)}C_L$ by Cauchy–Schwarz within each eigenspace. Along primes every group is a singleton and the normalized collision sum is $(1+o(1))C_L$. In general,
\[
 \log(D/D_{\rm eff})/L\le \log2-1/2+(1-\varphi(L)/L)\log2+o(1).
\]
For $L=p^k$, $p\ge11$, the limsup is bounded by $(12/11)\log2-1/2<0.258$. For example $\log2<0.694$ by summing the exponential series through order six. All error terms here depend on $L$ alone. Together with the counting bound this gives the desired strict ordering of exponents.

## Exact rate of atypical diagonal weight

The same radial inequality gives $\log p_K\le O(L)-(1-1/L)L^2(d-o(1))^2/4$ when $|J-\bar J|\ge d$. There are at most $2^L$ configurations and $W\to1$. This proves the upper bound even after grouping, because an entire energy eigenspace is either atypical or typical.

For the reverse bound fix $d<b<1/2$ and write $f_k=m/L+b\sin(k+\phi)$; all values lie in $[0,1]$ eventually. In grid order, set the occupation to the differences of successive rounded cumulative sums of the $f_k$, using $\lfloor x+1/2\rfloor$. The total is $m$, and prefix discrepancy is at most one. Summation by parts against sine and cosine gives $E=O(1)$ and $J=b+O(1/L)$, using the exact trigonometric sums of degree at most two. Hence this deterministic configuration is in the shell and atypical for each sufficiently large integer $L$. The measures $L^{-1}\sum_{k\in K}\delta_k$ converge weakly to $f(\theta)d\theta/(2\pi)$ with $f=1/2+b\sin(\theta+\phi)$, by the same discrepancy estimate (first for smooth test functions).

To take the limit of the log Vandermonde, truncate its kernel at angular distance $\epsilon$. For each occupied point at most two other points can occur at each grid distance $2\pi j/L$. The absolute small-distance contribution to the pair sum divided by $L^2$ is bounded by $O(\epsilon(1+|\log\epsilon|))+O(\log L/L)$, by summing $1+|\log(j/L)|$ for $j\le\epsilon L$ and comparing to its integral. The bounded limiting density has the corresponding integrable singularity. The omitted diagonal of the truncated kernel has weight $O(1/L)$ at fixed $\epsilon$. Weak convergence on the continuous truncated kernel, followed by $\epsilon\downarrow0$, now yields
\[
 \lim L^{-2}\log p_K
 =\iint\log|e^{iu}-e^{iv}|\, f(u)f(v)\,\frac{du\,dv}{(2\pi)^2}
 =-\sum_{s\ge1}|\widehat f_s|^2/s=-b^2/4 .
\]
Here $-m\log L=o(L^2)$. The integral follows from the Fourier series for $\log|1-e^{iu}|$ (or radial regularization and integrability); the only positive-frequency coefficient of $f$ has modulus $b/2$. This one configuration gives the lower bound. Let $b\downarrow d$. The proof in fact yields the same $-j^2/4$ for any fixed current threshold $0<j<1/2$ in place of $d$.

## Interpretation

These probabilities concern the energy drawn from the quench and the eigenstate mean of the specified local observable. They do not estimate a thermalization time or the distribution of single-shot local measurements. The coupling can be changed within the stated unitary-dressing family. Stability under arbitrary nonintegrable perturbations is open. For general composite lengths only the two rarity laws and the totient-dependent effective-dimension bound have been established here. Prime-ring free-fermion thermalization, the discrete Gross–Witten formulation of the XX chain and matrix-model treatments of quenches all have precedents. The quadratic log-gas energy used above is classical. We use it jointly with a narrow, perpendicular energy constraint, the uniform shell counting rate and the projected distinct-energy dimension. [Finite XX chains and discrete matrix integrals](https://arxiv.org/abs/1612.03463). [Shiraishi and Tasaki](https://arxiv.org/abs/2310.18880). [Work statistics and random matrices](https://arxiv.org/abs/2509.09640).

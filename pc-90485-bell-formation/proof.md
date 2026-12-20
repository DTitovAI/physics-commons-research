# Formation cost of every Weyl–Bell mixture by finite affine witnesses

## Statement and interpretation

Let $d\ge3$, $s=d^2$, $W_i=X^aZ^b$ for $i=(a,b)\in\mathbb Z_d^2$, and $\Phi_i=(I\otimes W_i)\Phi$, where $\Phi=d^{-1/2}\sum_k |kk\rangle$. Write $\rho_p=\sum_i p_i|\Phi_i\rangle\langle\Phi_i|$ for any probability vector, including boundary points. Entropies are in bits. This concerns the single-copy roof requested in [PC-90485, proposal 3616](https://github.com/OpenRSI-Foundation/physics-commons/issues/3616).

For an integer $M\ge2$, Section 2 constructs a finite rational polyhedron, independent of $p$, with vertex set $\mathcal V_M$. Write $U_M(p)=\max_{y\in\mathcal V_M} y\cdot p$. Put $f_1=0$ and for $n\ge2$ define

$$f_n(a)=h_2(v)+v\log_2(n-1),\qquad v=\min(a,1-1/n)\quad (a\ge0),$$

with $h_2$ the binary entropy. Set $\epsilon_M=f_d(28d/M^2)+M^{-2}$. Then

$$\boxed{\quad U_M(p)-\epsilon_M\ \le\ E_F(\rho_p)\ \le\ U_M(p) .\quad} \tag{1}$$

Both sides have certificates. The upper one is a physical ensemble of the exact input. Every adjusted lower affine function is valid on every pure state. In particular put $L_0=0$ and $L_m=\max(L_{m-1}, U_{2^m}(p)-\epsilon_{2^m})$. An exact, absolutely convergent formula is

$$ E_F(\rho_p)=\sum_{m=1}^\infty (L_m-L_{m-1}).\tag{2}$$

The remainder after $m$ terms is between zero and $\epsilon_{2^m}=O_d(m4^{-m})$. Section 4 gives a specified limit selecting a single attaining ensemble of at most $d^4$ pure states, also when minimizers are not unique. The value and the cost error have effective bounds. No uniform convergence rate for individual optimal amplitudes is asserted. The general construction is expensive. Section 5 gives a closed one-variable answer on every two-label edge and identifies exactly when mixing different populations helps there.

## 1. Seeds and populations

For a coefficient vector $c$, set

$$|\psi_c\rangle=\sum_i c_i|\Phi_i\rangle,\qquad
B_c=d^{-1/2}\sum_i c_i W_i,\qquad \tau_c=B_c B_c^\dagger.$$

This is the unnormalized Bob marginal. Its trace is $\|c\|^2$ by Weyl orthogonality. For unit $c$, $S(\tau_c)$ is also the entropy of the other marginal.

Average a pure state over $\bar W_j\otimes W_j$. Each basis vector picks up its conjugation character under $W_j$. Distinct labels have distinct characters, as can be seen by testing the two generating Weyls even at composite $d$. Thus this local twirl yields precisely $\rho_{q(c)}$ with $q_i(c)=|c_i|^2$. An ensemble for $\rho_p$ must have mean population $p$ by taking diagonals. Conversely, given seeds with those mean populations, twirling each realizes the input at exactly the same cost. This is the finite symmetry reduction of [Vollbrecht and Werner](https://arxiv.org/abs/quant-ph/0010095).

For completeness the graph of unit seeds $(q(c),S(\tau_c))$ is compact, and its finite convex hull is compact by Carathéodory's theorem. Its lowest point at fixed $p$ is attained. When more than $s$ positive weights occur, some nonzero real linear combination of their populations vanishes. Its coefficients sum to zero. Change the weights in the direction of that dependence with nonpositive cost slope up to the first zero weight. Iterate. This proves that $s$ seeds suffice. Zero populations force the same zeros in all positive-weight seeds.

## 2. A finite formula at each scale

Take every nonzero vector with coordinates

$$ b_i=(j_i/M)^2 \exp(2\pi \mathrm i\,\ell_i/M),\quad
j_i\in\{0,\dots,M\},\quad 0\le\ell_i<M\ \text{integer}.$$

The mesh is quadratic in **amplitude**. Vectors need not be normalized. There are at most $(1+M^2)^s-1$ of them. Set $t_b=\|b\|^2$, $q_{bi}=|b_i|^2/t_b$, and choose rational prices $a_b$ with

$$S(\tau_b/t_b)\le a_b\le S(\tau_b/t_b)+M^{-2}.$$

For a definite choice use the upper endpoint of the first rational enclosure of width at most $M^{-2}$ in the following procedure. Isolate the ordered real algebraic eigenvalues with multiplicity (roots of unity give algebraic entries). Treat exact zeros as zero cost. At stage $k=1,2,\ldots$ enclose each positive eigenvalue in its closed dyadic bin at precision $2^{-k}$ using the floor for the lower end. Skip stages with a zero lower endpoint. Apply interval arithmetic to $-x\ln x/\ln 2$ and sum. At rational endpoints use $z=(x-1)/(x+1)$ and the first $k$ terms of $2\sum_{h\ge0}z^{2h+1}/(2h+1)$ with error at most $2|z|^{2k+1}/((2k+1)(1-z^2))$. Skip intervals containing zero in the denominator. This terminates for each finite dictionary. Any other certified prices within the stated tolerance give the same limit.

Use the dual pair

$$\begin{aligned}
U_M(p)&=\min_{\lambda\ge0}\left\{\sum_b\lambda_b a_b:\ \sum_b\lambda_b q_b=p\right\}\\
&=\max_y\left\{ y\cdot p:\ y\cdot q_b\le a_b\ \text{for all }b\right\}.\tag{3}
\end{aligned}$$

The coordinate vertices occur, so primal feasibility holds and weights sum to one. The dual is nonempty, contains no line, and has finite maximum by LP duality. Thus one may use its vertices $\mathcal V_M$, obtained by solving every independent set of $s$ tight constraints and keeping feasible solutions. This is an explicit finite recipe with only rational constants except the input $p$. A basic primal optimizer uses at most $s$ positive columns. Twirl the corresponding vectors $b/\sqrt{t_b}$ as in Section 1. This proves the upper bound.

For computable real $p$, evaluation of a finite maximum to prescribed precision uses interval approximations to the finitely many linear forms. It requires no exact comparison of the coordinates of $p$. Section 4 also supplies feasible ensembles without selecting an exact LP basis at a degenerate real input.

## 3. Why the lower witnesses apply off the grid

Fix a unit $c$, with arbitrary phases. For each coordinate put $x=|c_i|$. Choose a random amplitude $R$ on the adjacent mesh endpoints $a=(j/M)^2$, $b'=((j+1)/M)^2$ bracketing $x$. Use upper probability $(x^2-a^2)/((b')^2-a^2)$, so $\mathbb E R^2=x^2$. At a mesh point choose it deterministically. For $j\ge1$,

$$0\le x-\mathbb E R=\frac{\operatorname{Var}R}{x+\mathbb E R}
\le \frac{(2j+1)^2}{M^4 x}\le 9/M^2.$$

In the first interval the difference is at most $1/M^2$. Independently interpolate the unwrapped angle between adjacent phase points with its exact mean $\theta$ (use any angle at zero). Its variance is at most $\pi^2/M^2$. Taylor's formula with second derivative of modulus one gives $|\mathbb E e^{\mathrm i\Theta}-e^{\mathrm i\theta}|\le\pi^2/(2M^2)$. Using independent choices yields a random vector $b$ on the mesh, possibly zero, with

$$\mathbb E |b_i|^2=|c_i|^2,\qquad \mathbb E t_b=1,\qquad
\|\mu-c\|\le\delta=14d/M^2,\quad \mu=\mathbb E b.$$

Assign the normalized vector at each nonzero outcome weight $\Pr(b)t_b$. The zero vector contributes zero. These weights sum to one and give exactly $q(c)$ in (3), with no division by a small input population.

To control cost, in Bell coordinates the covariance $\mathbb E bb^\dagger-\mu\mu^\dagger$ is positive of trace $1-\|\mu\|^2\le2\delta$. Also $\|\mu\mu^\dagger-cc^\dagger\|_1\le2\delta$ by expanding the difference and using $\|\mu\|\le1$. After partial trace the trace distance (half the trace norm) between $\mathbb E\tau_b$ and $\tau_c$ is at most $2\delta$. Entropy concavity and the [sharp entropy continuity inequality](https://arxiv.org/abs/quant-ph/0610146) with the monotone cap in $f_d$ give

$$\sum_{b\ne0}\Pr(b)t_b S(\tau_b/t_b)
\le S(\mathbb E\tau_b)\le S(\tau_c)+f_d(2\delta).$$

For **every** dual feasible $y$, multiply its finite constraints by the new weights and sum. The result is

$$\sum_i (y_i-\epsilon_M)|c_i|^2\le S(\tau_c).\tag{4}$$

This is a global pure-state certificate. Averaging (4) over any decomposition, including one with coherences that cancel only in the average, proves the lower bound in (1). Taking the running maximum proves (2) by the stated continuity modulus.

If solving on a known support face, all other grid columns can be omitted in the primal. To export a dual witness from that face, keep its prices on the support and use $-sM^4(\lceil\log_2 d\rceil+1)$ on all missing labels. Every original coordinate price is at most $\log_2 d+M^{-2}$ by the single-label columns. A column crossing the face puts at least $1/(sM^4)$ mass outside it, hence has nonpositive dual value. This proves feasibility in the full polyhedron before the uniform shift.

## 4. A specified attaining ensemble

An arbitrary choice of optimal LP bases along a sequence of meshes could oscillate among different minimizers. Here is a selection rule in a fixed number of coordinates. Its finite outputs are feasible and its limit gives the ensemble itself.

Use $s$ complex unit columns $u_i\in\mathbb C^s$, also allowing arbitrary unit columns when $p_i=0$. Form the $s$ rows

$$Y_{ji}=\sqrt{p_i}\,(u_i)_j,\quad y_j=Y_{j,:},\quad t_j=\|y_j\|^2,\qquad
F_p(u)=\sum_{j:t_j>0} t_j S(\tau_{y_j}/t_j).$$

These parameters describe precisely the required arrays of subnormalized seeds of length $s$, padding shorter ensembles by zeros. They enforce all mean populations identically. With two registers $J,K$ of size $s$, the unit vector

$$|\Omega\rangle=\sum_{j,i}Y_{ji}|j\rangle_J|j\rangle_K|\Phi_i\rangle_{AB}$$

has $F_p=S(BJ)-S(J)$, since tracing out $K$ makes $J$ classical. If corresponding columns differ in Euclidean norm by at most $a$, the two vectors differ by at most $a$ by the normalization of $p$. Trace distance of the pure states is bounded by this vector distance, and decreases under partial trace. Thus $F_p$ changes by at most $f_{ds}(a)+f_s(a)$. This includes zero rows. In particular $F_p$ at computable inputs is computable to arbitrary accuracy even without deciding if a row is zero. For instance one may approximate the two density matrices by rational matrices with an eigenvalue error bound from the operator norm and use continuity of $-x\log_2 x$ on $[0,1]$ including zero.

Subdivide the real cube $[-1,1]^{2s^2}$ by halving each side at each level, using closed boxes. Order the children by the lexicographic order of their lower/upper bit choices in column order, real then imaginary for each entry. A box meets the product of spheres iff, in each column, the sum of the lower ends of the squared-coordinate intervals is at most one and the sum of their upper ends at least one. To choose a representative, start at those lower ends and allocate the remaining squared norm in coordinate order up to each capacity. Take the smaller allowed signed square root wherever there is a choice. This uses only rational tests and square roots.

At depth $m\ge1$ take $M=2^m$, $\eta=4^{-m}$ and

$$B_m=f_{ds}(2\sqrt{2s}\,2^{-m})+f_s(2\sqrt{2s}\,2^{-m}).$$

This bounds cost variation within any one box. Use rational upper approximations to $F_p$ at the representative, $U_M(p)$ and $B_m$, each with excess at most $\eta$, denoted by hats. Start with the full cube. Keep a child of a retained box iff it meets the spheres and

$$\widehat F_p\le\widehat U_M(p)+\widehat B_m+\eta.$$

Any fixed deterministic choice of the enclosing routines suffices, used once per test. Every box containing a global minimizer and all its ancestors pass, by (1) and the variation bound. Every surviving representative has cost at most $E_F+\epsilon_M+B_m+3\eta$.

At each level take the representative of the surviving box with the first **address**, ordered by the full sequence of child choices from the root. For any fixed prefix length the selected prefix can only increase lexicographically as the level grows, since a rejected ancestor can never reappear. It therefore stabilizes among a finite set. The representatives consequently converge to a specified tuple $u^*$ in the closed product of spheres. Their costs converge to the value in (2). This establishes attainment without assuming uniqueness or choosing an unspecified subsequence.

For each nonzero row of $Y(u^*)$ use the $d^2$ states

$$ (\bar W_\ell\otimes W_\ell)|\psi_{y_j/\sqrt{t_j}}\rangle
\quad\text{each with weight } t_j/d^2.$$

By construction their density matrix is exactly $\rho_p$, and their average entropy equals the matching global lower limit. The same prescription at any finite depth gives the exact density matrix and a certified excess cost. The stabilization proof controls the limit, not how many digits of an individual minimizer are already stable. For arbitrary real parameters these formulas are interpreted with arbitrarily precise input enclosures.

Two optional specializations follow immediately. At fixed population the pure phase minimum is approximated from above by the minimum on the uniform $M$-phase grid with amplitudes held fixed, with error at most $f_d(\pi/M)$ by nearest-angle rounding. Also, for algebraic $p$ exact zero cost is decidable by real polynomial feasibility. Ask for at most $s$ unit product seeds and nonnegative weights of sum one with mean Bell populations $p$. Necessity follows from Section 1 and vanishing pure entropy, and sufficiency by twirling. Splitting real and imaginary parts gives a real closed field decision problem.

## 5. Exact answer on all two-label faces

Take two distinct Weyl labels of probabilities $p,1-p$ and let $r$ be the order of their difference in $\mathbb Z_d^2$. Equivalently it is the smallest positive power making the relative Weyl scalar. Thus $r\mid d$ and $r\ge2$. Define

$$x=|2p-1|,\quad t=\sqrt{1-x^2},\quad c_j=\cos(2\pi j/r),\quad
K_r(t)=\frac1r\sum_{j=0}^{r-1}(1-tc_j)\ln(1-tc_j),\quad
H_r(x)=\log_2 d-K_r(t)/\ln 2,$$

with $0\ln0=0$. The answer is $H_r(x)$ for every $r\ne3$. For $r=3$ there is one $x_0\in(0,1)$ with

$$H_3(1)-H_3(x_0)=(1-x_0)H_3'(x_0).$$

Use $H_3$ up to $x_0$, followed by the straight segment to $(1,\log_2 d)$. In particular a mixture of different populations is strictly beneficial precisely for $r=3,\ x_0<x<1$ on these edges. This concerns the single-copy roof.

**Phase minimization.** Multiply by a local unitary to make one term the identity and absorb a scalar phase so the other has $r$th power identity. Its smaller positive powers are traceless Weyls, so discrete Fourier inversion gives each $r$th root of unity multiplicity $d/r$. The reduced eigenvalues are $(1-t\cos(\phi+2\pi j/r))/d$ with these multiplicities, after including a minus sign in the relative phase convention. To minimize entropy maximize the mean of $(1-u)\ln(1-u)$ at $u=t\cos(\phi+2\pi j/r)$. Its expansion

$$(1-u)\ln(1-u)=-u+\sum_{k\ge2}\frac{u^k}{k(k-1)}$$

converges absolutely even at the endpoints. The linear mean vanishes. Every cosine power has nonnegative Fourier coefficients, and averaging over the roots retains only frequencies divisible by $r$. Hence all the surviving moments are maximized simultaneously at $\phi=0$. This gives $H_r$ with an explicit seed.

**Convexity test.** No positive-weight seed of an ensemble on this edge can have any other population. It suffices to take the lower convex envelope in $p$. Suppress the subscript on $K,H$. In the interior,

$$H'(x)=\frac{xK'(t)}{t\ln 2},\qquad
H''(x)=\frac{K'(t)-t(1-t^2)K''(t)}{t^3\ln 2}.$$

The power expansion implies $K'(t)\ge t\,r^{-1}\sum c_j^2$, equal to a lower bound of $t$ for $r=2$ and $t/2$ otherwise. Furthermore

$$K''(t)=\frac{A_r(t)-1}{t^2},\quad
A_r(t)=\frac1r\sum_j\frac1{1-tc_j}
=\frac1x\frac{1+q^r}{1-q^r},\qquad q=\frac{t}{1+x}.$$

The last equality follows by writing $t=2q/(1+q^2)$ and averaging the geometric Fourier expansion $x^{-1}(1+2\sum_{n\ge1}q^n\cos(n\theta))$. For $r\ge4$, $A_r\le A_4=(1+x^{-2})/2$, so $tx^2K''\le t/2$. For $r=2$ direct summation gives $tx^2K''=t$. Thus $H$ is nondecreasing and convex, and composing with $|2p-1|$ preserves convexity, with endpoints by continuity.

**The exceptional order.** For $r=3$,

$$K'=\tfrac13\ln\frac{1+t/2}{1-t},\qquad K''=\frac1{(1-t)(2+t)},\qquad
W=K'-\frac{t(1+t)}{2+t},\qquad
W'=\frac{t(t^2+3t-1)}{(1-t)(2+t)^2}.$$

Thus $W(0)=0$, $W$ decreases then increases to infinity and has exactly one interior zero. As $x$ increases, $t$ decreases. Consequently $H$ is first strictly convex then strictly concave. Its right derivative at zero is zero by the logarithmic formula. The function $H(1)-H(x)-(1-x)H'(x)$ starts positive, has derivative $-(1-x)H''(x)$ and is negative in the strictly concave part, approaching zero at one. This proves the tangent claim and gives a scalar bisection recipe. The tangent is below the arc up to the inflection by convexity and from there to the endpoint by concavity of the difference. Joining at the tangent gives a nondecreasing convex minorant, still convex after reflection about $p=1/2$. Any convex minorant is bounded above on the last segment by interpolation of its values at the two ends. This proves maximality and strict improvement in the stated open interval.

Use the minimizing phase seed and its twirl wherever the arc applies. On the chord take weight $(1-x)/(1-x_0)$ on the tangent population on the same side of the midpoint and the rest on the corresponding pure Bell endpoint. This realizes the population and the lower envelope exactly. For $d=3$ it recovers the benchmark in the proposal. The classification uses the relative order, so it also distinguishes different types of edges in a single composite dimension.

## 6. Arithmetic of the optional rational-input evaluator

[evaluate.py](evaluate.py) uses another choice of admissible rational prices in Section 2. All parts of its value calculation use integers and fractions. The tests in [check.py](check.py) additionally use ordinary numerical diagnostics.

**Matrix.** Omit the common scalar and form $B=\sum_i j_i^2 e^{2\pi\mathrm i\ell_i/M}W_i$ on the requested support of size $n$. At precision $T=2^k$, replace each combined root of unity by a Gaussian integer divided by $T$, with error at most $2/T$. For the bound, the identity $\pi=16\arctan(1/5)-4\arctan(1/239)$ follows by the tangent addition rule. With $k\ge12$ terms in each alternating series its error is bounded by $20/5^{2k+1}$. Rounding the angle down with eight guard bits and truncating the exponential before a term of absolute size below $1/(256T)$ contributes at most $2/(256T)$ more, using the real-parameter Taylor remainder for the complex exponential. Final rounding of the two components has error at most $1/T$. Fourth roots are exact.

Orthogonality gives $\|B\|_F^2=d\sum j_i^4$. By the triangle inequality the relative Frobenius error is at most $2n/T$, as $\sum j_i^2\le n\sqrt{\sum j_i^4}$. Normalizing both matrices to Frobenius norm one at most doubles that error. The marginal operator norm error is at most $8n/T$ by expanding the difference of the two products, so the same holds for each ordered eigenvalue. The code takes $T$ large enough to keep the rounded matrix nonzero.

**Spectra and prices.** The integer Gram matrix of the rounded matrix before normalization has trace $N$. Newton identities give its monic characteristic polynomial $P$ in integers. To count eigenvalues of the normalized matrix strictly above $h/T$, count sign changes ignoring zeros in $T^d P((X+hN)/T)$. This is the coefficient shift in the code. Descartes' rule is exact here since all roots are real. Indeed after factoring out zeros, the variations for $X$ and $-X$ sum to at most the degree (over a gap of length $l$ between nonzero terms the combined count is at most $l$), while the counts of positive and negative roots sum to that degree. Bisection thus locates each eigenvalue including multiplicities to $1/T$.

The total error per original eigenvalue is at most $\Delta=(8n+1)/T<1/4$. On any interval of this length, integrate $(-\ln x+1)/\ln 2$, which dominates the absolute derivative of $-x\log_2 x$. This bounds the variation by $\Delta(-\log_2\Delta+2/\ln2)\le\Delta(k+3)$. The program adds and subtracts $d$ times this error, using the logarithm enclosures of Section 2 after rescaling to $[1,2]$. It increases $k$ until the upward-rounded price and the lower enclosure differ by at most $M^{-2}$. All errors tend to zero.

**Finite program.** Fix the first nonzero phase to zero. Proportional integer amplitude profiles give identical sets of normalized vectors up to the enumerated phases, so one such profile per population suffices. Use the cheapest phase for each retained population, and solve the resulting rational primal and dual starting with the coordinate vertices, with Bland's least-index pivot rule. The returned basis and dual are checked against every retained column. The proof of (4) only needs an available price at each population no higher than the cost of any corresponding phase plus the tolerance. Taking minima preserves that property. The omitted normalization and any common phase do not change the twirled seeds. The output also encloses the error modulus upwards and clips the lower bound at zero.

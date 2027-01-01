# A conditional corner comparison and a determinant for exponential polymers

Denis Titov · PC-91648 · partial result

## 1. Statements

On $\{0,\ldots,M\}\times\{0,\ldots,N\}$ take independent rate-one exponential vertex weights. Write $p(\gamma)$ for the probability of a prescribed east/north path maximizing their sum. All ties have probability zero. Let $C_{M,N}=p(E^M N^N)$, also equal by reversal to $p(N^N E^M)$.

**Theorem 1 (local comparison in arbitrarily large rectangles).** For $M,N\ge4$ and **every** three-east, three-north word $\sigma\ne EEENNN$,
$$
 p(E^{M-3}\sigma N^{N-3})<C_{M,N}.
$$
In fact the strict comparison holds conditionally for almost every assignment of **all weights outside** the bottom-right three-by-three step block. The corresponding weak inequality holds for $M,N\ge3$. Coordinate reflection and reversal give the opposite-corner versions. This includes, for instance, $E^{n-3}NENENE N^{n-3}$ and $E^{n-3}NNNEEE N^{n-3}$ for every $n\ge4$.

**Theorem 2 (reference probability).** For $m\ge h\ge1$, $C_{m,h}$ is given by the two-variable determinant integral (4) below, with a polynomial arithmetic algorithm for exact evaluation. For fixed $h$,
$$
 \lim_{m\to\infty} m^{h/2} C_{m,h}
 =\frac{(2h)!}{h!(h+1)}
   \mathbb E\left[\frac1{\prod_{i=1}^{h}(\xi_{h+1}-\xi_i)}\right],                 \tag{1}
$$
where the increasing $(h+1)$-point GUE spectrum has density proportional to
$e^{-\sum \xi_i^2/2}\Delta(\xi)^2$, $\Delta(u)=\prod_{i<j}(u_j-u_i)$.
In particular (1) uses fixed height and gives no diagonal asymptotic.

The question on [PC-91648](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91648) and [McKeown and Nakajima](https://arxiv.org/abs/2608.11378v2) asks about **all** paths at every square size. Earlier [#16739](https://github.com/OpenRSI-Foundation/physics-commons/issues/16739) gave a single flip, a turn penalty and quantitative corner estimates. [#17538](https://github.com/OpenRSI-Foundation/physics-commons/issues/17538) sharpened the upper bound. [#17688](https://github.com/OpenRSI-Foundation/physics-commons/issues/17688) gave squares through 17, the outer strip $E^{M-1}N^sEN^{N-s}$ and its symmetries, and all three-row rectangles. We use the marked-clock idea of the finite checks and extend the interlacing approach in the [three-row argument](https://github.com/Zhong-Chenchen/openrsi/blob/a45a35b742cb8627a484f3b93869c2ea412d0bae/PC-91648/submission/three-row-theorem.md). Our comparison allows arbitrary exterior times and multiple internal bends. It neither enlarges the certified list of **complete** squares nor includes all long strips.

## 2. Conditioning on the exterior

For now use a bottom-right block of $w$ east steps and $h$ north steps, in local coordinates $0\le i\le w,\ 0\le j\le h$. Its vertices are the only random variables left. Write $a=M-w$.

When $a>0$ let $r_j$ be the exterior maximum from the original start through $(a-1,j)$, including the last vertex. Subtract $r_0$ from every time. This makes the left releases $0=R_0<R_1<\cdots<R_h$, $R_j=r_j-r_0$. When $a=0$ use $r_0=0$ and all releases zero. Run independent rate-one clocks in the block. Each vertex starts after its west and south predecessors finish and any left release at that vertex has occurred. Missing constraints are dropped. Its finishing time is the last-passage time by the maximum recursion.

If $N>h$, let $V_i$ be the best exterior continuation beginning at $(a+i,h+1)$, counting that vertex. Then $V_i>V_{i+1}$. Otherwise set every $V_i=0$. At a fixed terminal block completion time $t$ the proposed path through the block's southwest and northeast corners has to beat

1. paths avoiding the block, a common lower cutoff on $t+r_0+V_w$,
2. paths entering elsewhere and ending at the block's northeast corner, tested by the last-predecessor rule below,
3. paths leaving earlier through the top, tested by upper deadlines $D_i=t+V_w-V_i$ on the top vertices $0\le i<w$.

These cases exhaust the possibilities, since a path intersecting the block enters via the left and leaves via the top, with the obvious endpoint conventions. For case 3 the completion time already maximizes over all entrances. All top completions follow the last release, so the density is zero unless
$0\le R_1\le\cdots\le R_h\le D_0\le\cdots\le D_{w-1}\le t$.
For fixed $t$ the deadlines are deterministic. The resulting density integrates over $t$ with the common cutoff. This use of time-dependent deadlines follows also by writing the joint density of an ordered list of clock completions and integrating its first entries with the last one set to $t$.

## 3. A positive expansion for any block

A state is an order ideal $I$ of completed sites and a marked enabled site $z$ on the word being tested. Initially $I$ is empty and the southwest site is marked. If a site other than the mark fires, add it to the ideal. When the mark fires, its prescribed successor must become enabled at that instant. Otherwise kill this history. If the successor becomes enabled, move the mark there. This is exactly the criterion that the firing site is the last predecessor, including the competing left release. A coincident external release and random firing has probability zero. At the very end use the rate-one density of the northeast firing with all other sites completed and the northeast site marked.

Between successive markers (the $h$ releases followed by the $w$ deadlines) use the transient generator $L$ acting on row distributions. Its diagonal is minus the number $r$ of enabled sites, **including** firing choices that kill the word. Each surviving transition adds 1 to the appropriate matrix entry. Releases only change future enabled sets. A deadline discards all states lacking the required completed site. On live histories there is always an enabled mark. Thus the scalar density is a product of initial and terminal vectors, filters and $e^{uL}$, one factor per interval of length $u$.

For each interval list all possible strictly positive rates in decreasing order, repeated up to the maximum number of visits at that rate along an increasing chain of possible ideals in that interval. Denote this list by $r_1,\ldots,r_b$ (local indices). It is the same for all words. Ignoring the mark and allowing all enabled additions except the terminal firing is safe when computing these maxima. The smallest possible ideal starts empty or consists of the full columns forced by earlier deadlines. Longest-chain dynamic programming on ideals computes the multiplicities.

Put $P_0=I_{\rm mat}$ and $P_k=\prod_{\ell=1}^k(L+r_\ell I_{\rm mat})$. Then
$$
 e^{uL}=\sum_{k=0}^{b-1} P_k
   \left(e^{-r_1\cdot}*\cdots*e^{-r_{k+1}\cdot}\right)(u).                \tag{2}
$$
Here the kernels live on nonnegative time and $*$ is convolution. To verify (2), expand each entry of $(sI_{\rm mat}-L)^{-1}$ as a finite sum over directed chains. Its denominator on each chain is the product of $s+r$ over visited states. Hence the common denominator divides $\prod(s+r_i)$ and $P_b=0$, for example by expanding the polynomial times the resolvent at infinity. Telescoping the resolvent with the successive $L+r_i I_{\rm mat}$ now gives (2) by Laplace inversion. The scalar kernels are positive for $u>0$ and nonnegative at zero.

Consequently a sufficient comparison is coefficient by coefficient in the product of the interval bases, for arbitrary real times satisfying the ordering. This comparison is finite without a time grid. A single positive difference makes the inequality strict whenever all intervals have positive length.

## 4. Exact certificate for Theorem 1

For $w=h=3$ the basis lengths are $4,10,18,26,18,10,4$. [check.py](check.py) compares the product coefficients with those of $EEENNN$ for every other word. At the central interval each prefix supplies two vectors $(A_0,A_1)$, one per word, and each suffix two columns $(B_0,B_1)$. The check is
$$
 A_0 P_k^{(0)} B_0 \ \ge\ A_1 P_k^{(1)} B_1.                              \tag{3}
$$
The routine `build` uses row-major masks. `setup` generates the transitions, transposing those after the central interval. `series` successively multiplies by $L+r_\ell I_{\rm mat}$. `side` applies the intervening filters in the corresponding direction. When going backwards across a deadline, the required completed column is already present and the column vector is extended by zero. In the forward direction a release leaves a previously enabled mark enabled.

All coefficient vectors used are checked nonnegative, with the following safe early exit. If the alternative's vector vanishes, it stays zero through the remaining powers in the same interval. The omitted reference contributions are nonnegative: each chain with holding denominators taken from the decreasing list has a nonnegative expansion in the prefix fractions of (2). Indeed cancel a matching largest remaining rate at the front, or for a skipped larger $R$ and next smaller $r$ use
$1/(s+r)=1/(s+R)+(R-r)/((s+R)(s+r))$,
keeping the other factors. Induction on the available list proves the claim. The scalar kernels are linearly independent by their distinct orders at zero, so this also proves entrywise nonnegativity of the $P_k$. Zero alternatives discarded at filters obey the same rule. Identical paired vectors after division by a **common** positive gcd need only one test.

The default computation checks many dot products at once. Each scalar has a separate base-$2^{224}$ digit. The program checks both products are less than $2^{223}$ in every digit by bounding a vector sum times a maximum entry. Preloading each digit with $2^{223}$ allows subtraction with no carries or borrows. All high bits remaining set is equivalent to (3). The option `--plain` uses individual integer dot products. Both calculations gave 12,876,558 comparisons after the reductions, with a strict witness for every one of the 19 words. See [output](check.txt).

If $M,N\ge4$, all releases and deadlines within each group are strictly ordered almost surely. Every sufficiently large $t$ makes the middle interval positive and beats the exterior cutoff. Thus strictness survives integration, even at fixed exterior. Vanishing intervals when the block touches an endpoint still give the weak inequality. This proves Theorem 1.

## 5. A determinant for the reference probability at any size

Take $m\ge h$ and the north-first corner on an $m$ by $h$ step rectangle. Use increasing eigenvalue order. For $u\in\mathbb R$, let $p_j(u)=\mathbf1_{\{u>0\}}u^j/j!$. For $0<z<t$ use these $h+1$ functions (variable $u$):
$$
 f_i(u)=\frac{(-1)^i}{i!}p_{m-1-i}(u) \ (0\le i\le h-2),\quad
 f_{h-1}(u)=p_{m-1}(u-z),\quad f_h(u)=p_m(u-z).
$$
The first group is empty for $h=1$. Our formula is
$$
 C_{m,h}=\frac{1}{(h-1)!}
 \int_0^\infty\!\int_0^t e^{z-t}
 \det\left[
   \left(\int_0^t u^j e^{-u} f_i(u)\,du\right)_{0\le j<h}
   \ \bigg|\ f_i(t)
 \right]_{0\le i\le h}\,dz\,dt.                                       \tag{4}
$$

**Derivation.** Process the columns of the lower $h$ rows. Their last-passage maxima, from the origin to the top of these rows in each successive column, have the joint law of the largest eigenvalues of successive sums of independent complex Gaussian rank-one matrices in dimension $h$. Use [Dieker and Warren, Theorem 1.1 and §2.2](https://arxiv.org/abs/0812.1504) with unit exponential rates. Independence from the remaining top row is preserved. Let $z$ be the lower maximum at column zero. Its law is Gamma$(h,1)$, and the initial lower spectrum is $0^{h-1},z$. Write $d=z+E$ with $E$ the independent top exponential.

Track a hypothetical top path that always stays on top after reaching it. Starting at $d$, its time increases by a fresh exponential at each column. The corner survives exactly when each new lower maximum is less than the **preceding** top time. Indeed each required horizontal edge must be the winning predecessor. This is precisely interlacing of the augmented $(h+1)$-tuple. For strictly increasing initial lower eigenvalues, the transition density is the interlacing indicator times the exponential of minus the total increment, times the ratio of the new to old **lower** Vandermonde. This follows by multiplying the lower eigenvalue kernel by the independent top density and imposing survival.

Let $x$ be the initial augmented vector, $y$ the final one, and $x_-,y_-$ the first $h$ entries. The interlacing indicator with its exponential factor is $\det[k_1(y_j-x_i)]$ where $k_l(v)=e^{-v}p_{l-1}(v)$. Integrating over ordered intermediate vectors by determinant expansion, the Vandermonde ratios telescope and $k_i*k_j=k_{i+j}$. The surviving endpoint density is therefore
$$
 \frac{\Delta(y_-)}{\Delta(x_-)}
        \det[k_m(y_j-x_i)]_{1\le i,j\le h+1}.                           \tag{5}
$$
One can take $x_-\to(0^{h-1},z)$ with $z>0$ fixed. Survival is continuous in this limit by coupling the Gaussian updates with identical increments. The comparison equalities have probability zero due to the independent top weights. For the density, factor exponentials out of the determinant and use successive divided differences on the $h-1$ coalescing rows. Derivatives in the shift up to order $h-2$ of $p_{m-1}$ are continuous and polynomially bounded for $m\ge h$. Thus for bounded initial values dominated convergence in $y$ holds by the final exponential weight. The resulting rows are exactly the first group of $f_i$, and the remaining denominator is $z^{h-1}$.

The density of $z,d$ is $z^{h-1}e^{-d}/(h-1)!$ on $0<z<d$. The power cancels, leaving the exponential $e^{z-\sum y_i}$ after factoring the kernel. The last row integrated in $d$ from $z$ to infinity becomes $p_m(y_j-z)$ column by column. Only $t=y_{h+1}>z$ contributes. Finally integrate the lower ordered endpoints against the Vandermonde by multilinearity (equivalently expand it and permute the ordered chambers). This gives (4).

**Evaluation.** Entries in the determinant reduce to polynomials in $t,z,e^{-t},e^{-z}$ by integration by parts. Every expanded term including the outside exponential has the form $t^i z^j e^{-At-Bz}$ times a rational number with $A>0,\ A+B>0$. Indeed the last two rows each contribute an exponential in an integrated column and at most one can occupy the point-evaluation column. Setting $v=t-z$, the integral of that monomial is
$$
 \sum_{k=0}^{i}\binom ik
 \frac{(i-k)!(j+k)!}{A^{i-k+1}(A+B)^{j+k+1}} .
$$
For a polynomial arithmetic count, before the outside factor treat the four variables formally. Each entry has degree at most $m+h+1$ per variable, so the determinant has degree at most $(h+1)(m+h+1)$ per variable. Evaluate on a Cartesian grid of that degree plus one distinct integers in each coordinate and interpolate. This needs polynomially many rational operations in $m+h$. The small-size reference code uses the simpler subset expansion instead. It checks the formula against an independent clock recursion in all 36 rectangles $1\le h\le m\le8$. No extrapolation from these values enters (4).

## 6. Fixed-height limit

Here is a direct justification of (1), including control of nearly coinciding eigenvalues. Write $D(x)=\prod_{i=1}^h(x_{h+1}-x_i)$, $y_i=m+\sqrt m\,v_i$, $u_i=x_i/\sqrt m$, and $q_m(s)=\sqrt m\, k_m(m+\sqrt m\,s)$. From (5), conditional on $z,d$, the scaled survival probability $m^{h/2}$ times the original probability equals
$$
 D(x)\int_{v_1<\cdots<v_{h+1}} \Delta(v_-)
   \frac{\det[q_m(v_j-u_i)]}{\Delta(u)}\,dv .
$$
Repeated arguments mean divided-difference limits. For fixed $h$, $q_m$ and its derivatives through order $h$ converge to the corresponding standard Gaussian derivatives and are bounded by $C_h e^{-c|s|}$ for all sufficiently large $m$. To see this apply Fourier inversion also to $e^{\pm cs}q_m(s)$ for a fixed small $c$. Its transform has modulus
$e^{-\alpha\sqrt m}(1-\alpha/\sqrt m)^{-m}(1+\theta^2/(\sqrt m-\alpha)^2)^{-m/2}$
for $\alpha=\pm c$. The first two factors together are bounded, and the last is bounded by $(1+\theta^2/(4m_0))^{-m_0/2}$ for $m\ge m_0$, with $m_0>h+2$ sufficiently large. This is integrable with the required powers of $\theta$. At $\alpha=0$ the characteristic functions converge to the Gaussian one by expansion.

Taking row divided differences up to order $h$ thus bounds the quotient by
$C_h\exp(-c\sum |v_i|+c(h+1)d/\sqrt m)$.
The resulting majorant after multiplication by $\Delta(v_-)D(x)$ is integrable also in $z,d$ with their stated density, increasing $m_0$ if necessary. The quotient tends to
$\Delta(v)\prod_i\phi(v_i)/\prod_{i=0}^h i!$
where $\phi$ is the standard Gaussian density. Indeed the successive derivatives in the shift yield the monic Hermite polynomials divided by factorials. Multiplying this limit by $\Delta(v)$ gives the normalized ordered GUE density (normalization also follows by integrating the two monic Hermite determinants using their squared norms $i!$). Thus the remaining integral is the expectation in (1). Finally
$\mathbb E D(x)=\mathbb E[d^{h-1}(d-z)]=(2h)!/[h!(h+1)]$
by the initial density. This proves the limit.

## 7. What remains

The interval expansion is available for any finite block. We have no sign proof for all block sizes. In particular a calculation inside one bottom-right block cannot be iterated at arbitrary interior locations, where entrances through the bottom and departures through the right would add constraints. The reference formula alone does not compare the competing paths. For the exponential growth construction see also [Alberts and Cator](https://arxiv.org/abs/1907.00407).

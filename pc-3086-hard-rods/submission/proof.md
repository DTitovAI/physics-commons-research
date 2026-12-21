# A physical-coordinate obstruction to a thermal exponential cone in a quantum rod chain

## 1. Result

I use the negative alternative in [PC-3086](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3086). The model is an integrable **hard-constraint lattice gas**. There is a real excluded length even in the charge sector. Compression solves the spectrum, but a free-site density in the compressed chain is not the local probe in the question.

Tile a physical open interval of $L$ sites by vacancies $0$ of length one and rods $L_\sigma R$ of length two with $\sigma=\pm1$. The Hilbert space has the valid tilings as an orthonormal basis. Equivalently this is a gas of particles at their left ends with infinite nearest-neighbor exclusion, and the last site outside the allowed range of left ends. The Hamiltonian in lattice and hopping units is
$$
H=2N-\sum_{x,\sigma}\left(|0 L_\sigma R\rangle\langle L_\sigma R 0|+\mathrm{h.c.}\right)_{x,x+1,x+2}.
$$
The sum is over triples in the interval. $N=\sum_x n_x$ counts left ends. Write $S_x=\sigma$ at a left end and zero otherwise, so $S_x^2=n_x$. Both have norm one. The displayed bounded local terms also act on the ambient spin chain, preserving the tiling subspace term by term. Use the Gibbs state on the tiling space, with no invalid configurations. Local observables can be taken to be compressed spin matrices. One can enforce allowed transitions by checking the two adjacent boundary symbols. This gives representatives preserving the constraint, enlarging support by a fixed amount.

For fixed $T>0$, let $\omega$ be the bulk Gibbs limit, $\beta=1/T$, and let $\xi(T)$ be the supremum of exponential lengths of equal-time connected correlations of all fixed finite-support observables. An exponential length is the inverse supremum of admissible decay rates, allowing a prefactor depending on the observables and $T$. For $O=n,S$ put $K_O=[O_x(t),O_0]$ and
$$
C_O(x,t)=\lim_{\rm bulk}\operatorname{Tr}\rho^{1/2}K_O^\dagger\rho^{1/2}K_O,\qquad \rho=e^{-\beta H}/\operatorname{Tr}e^{-\beta H}.
$$
Time is real, $\hbar=k_B=1$. The limit is always taken before the large-distance test.

**Theorem.** The vacuum threshold has $z=2$ and $\xi(T)=O(T^{-1/2})$ as $T\downarrow0$. With $r=r(T)>0$ defined below and $a=1+r$, any positive-rate exponential exterior bound with finite prefactor for either probe must have
$$
v(T)\ge 2a .
$$
In fact for each fixed low $T$ and $0<c<2a$, for every sufficiently large integer $n$ there are $x>cn$ and $0\le t\le n$ with $C_S(x,t)\ge b_{T,c} n^{-4}$, where $b_{T,c}>0$. The same holds for $C_n$ (the subscript denotes the occupation probe). Ordinary finite-range locality supplies a finite outer speed. The proposed $O(T\xi(T))$ upper speed therefore fails. This tests exponential leakage, without imposing an order-one signal threshold. No lower bound uniform in $T$ on the signal amplitude is claimed.

### Compression and scattering

In each $N$ sector replace every rod by one occupied site and keep vacancies. There are $M=L-N$ compressed sites. The Hamiltonian is the $N$-fermion lift of $h_M=2I-\mathrm{adjacency}$ on the open path, tensored with the identity on an ordered word of $N$ colors. Indeed nearest-neighbor exchanges preserve order and have fermionic hopping sign $+1$ before the minus sign in $H$. The dispersion $\varepsilon(k)=2-2\cos k$ is quadratic at zero, the vacuum has energy zero, and the one-rod gap tends to zero. The two-body wave in ordered physical positions $x_1,x_2$ is a determinant in $x_1,x_2-1$. Thus the exchanged to incident plane-wave amplitude ratio at fixed color order is $-e^{i(k_2-k_1)}$. It depends on relative momentum. This excluded-volume collision also changes the effective propagation speed. The mapping changes the available volume with $N$ and acts nonlocally in physical coordinates. The example allows integrability and hard exclusion. It does not address a version requiring finite repulsion on an unconstrained tensor product, or nonintegrability.

Use zero-based coordinates, with $\eta_j$ the compressed occupation. A tile starts at
$$
X_j=j+\sum_{i<j}\eta_i.
$$
Write $\langle w\rangle=\int_{-\pi}^\pi w(k)\,dk/(2\pi)$. Define
$$
P=\langle\log(1+2e^{-P-\beta\varepsilon})\rangle,\qquad
f=\frac{2e^{-P-\beta\varepsilon}}{1+2e^{-P-\beta\varepsilon}},
\qquad r=\langle f\rangle,\quad a=1+r,\quad d=r/a.
$$
The scalar equation has one positive root by monotonicity. Quadratic bounds on $\varepsilon$ give $P=O(\sqrt T)$ and $r\asymp\sqrt T$. Let $\tau_M$ denote the unrestricted gauge-invariant free state on $M$ compressed sites with correlation matrix $F_M=f(h_M)$, meaning the displayed function of the energy. Write $\tau$ for its infinite version and $F$ for its convolution kernel. Average colors independently and uniformly wherever needed.

## 2. Rooting at a physical site

Here and below, an expression in compressed positions is used only after justifying its relation to physical Gibbs averages. For a fixed number-preserving local operator $O$, mark a physical site $x$ a fixed few sites to the left of its support. It is at offset $u=0,1$ in tile $j$. Pull back the local matrix with that offset to compressed sites starting at $j$, including the projector $\eta_j$ for $u=1$. Trace the affected ordered colors with the uniform law. This gives two finite, number-preserving, even matrices $B_u$ of norm at most $\|O\|$. Explicitly, take enough tiles to cover the interval even when all have length one, plus two spare tiles. On each local number sector expand the tiles, apply the physical matrix at the specified displacement from the mark and compress again. Equal input and output rod counts keep the tile count and both outside words unchanged. The uniform partial trace is a contraction. For disjoint neutral insertions with separated blocks the color traces factor. We will use the rule
$$
\omega(O)=a^{-1}\sum_{u=0}^1\tau(B_u). \tag{1}
$$
For a diagonal left-end count at the mark itself the same rule immediately gives $\omega(n_x)=d$.

### Proof of (1) at a deterministic bulk position

We include details to distinguish the fixed physical volume from an unrestricted free gas. Multiplying the physical partition function by $e^{-PL}$ gives exactly
$$
\sum_{M=\lceil L/2\rceil}^L c_M\,\Pr_{\tau_M}(N=L-M),
\quad c_M=e^{-PM}\det(1+2e^{-P-\beta h_M}).
$$
The factor 2 is the color multiplicity per particle. The open sine grid $k_j=\pi j/(M+1)$ gives $c_M\to c_*>0$ with exponentially small error at fixed $T$. Indeed the sum of the analytic even log symbol is $(M+1)P$ minus half the sum of its endpoint values, up to the exponentially converging periodic trapezoid error. Likewise the sine series for $F_M$ is the bulk kernel plus reflected and periodic images. Its entries decay exponentially in separation, and its difference from $F$ inside the chain is exponentially small in distance to the ends. These statements follow by expanding the even periodic symbol in its exponentially decaying Fourier series and using the product of two sines. The spectrum lies in $[\ell_T,2/3]$ with $\ell_T>0$.

We need a local count estimate for one interval (the denominator), or the two outside intervals of lengths $m_1=j,\ m_2=M-j-b$ on either side of an insertion $B$ on $b$ fixed sites. Here all counted lengths are comparable to $M$. With $k_0=1,2$ the number of intervals, $v_0=\langle f(1-f)\rangle>0$, the expectation with counts fixed to $n_i$ equals
$$
\tau(B)\prod_i\frac{\exp[-(n_i-rm_i)^2/(2v_0m_i)]}{\sqrt{2\pi v_0m_i}}
+O_T(M^{-(k_0+1)/2}). \tag{2}
$$
For the denominator take $B=1$. The error is absolute and uniform in the prescribed counts for fixed $B$ and bulk fractions.

To prove it, Fourier invert the counts. Any fixed neutral block matrix is a finite linear combination of second quantizations $\Gamma(V)$ of block unitaries. Occupation pattern projectors are products of sums of sign changes, and a mode permutation between patterns of equal size, multiplied by such projectors and a fermionic sign, supplies every matrix unit. For a one-particle unitary $U$ including count phases and this block, the free trace is
$\det(1-F_M+F_M U)$ by the exterior-power trace identity. Write $K=F_M$ and $G=1+\sqrt K(U-1)\sqrt K$. The determinant equals $\det G$ and
$$
1-G^\dagger G=\sqrt K(U^\dagger-1)(1-K)(U-1)\sqrt K .
$$
Thus its modulus is bounded by $\exp[-c_T\sum_i m_i|1-e^{i\theta_i}|^2]$, using $\det(G^\dagger G)\le\exp\operatorname{Tr}(G^\dagger G-1)$. Near zero the counting determinant without insertion has logarithm
$$
ir\sum_i m_i\theta_i-\tfrac12v_0\sum_i m_i\theta_i^2+
O_T(|\theta|+|\theta|^2+M|\theta|^3).
$$
The means are traces of interval restrictions and the variances are traces of $K_I-K_I^2$, with bounded end errors by the kernel estimates. Cross covariances are bounded by the sum of squared entries across a cut, also bounded. Higher terms have the stated remainder by the trace-log series. The block changes this determinant by a multiplicative factor $\tau(B)+O_T(|\theta|+e^{-c_T M})$ by finite-rank determinant reduction, since the inverse of the bare counting matrix is uniformly bounded near zero. This expansion permits a vanishing leading coefficient. For Fourier inversion rescale angles by $\sqrt M$. Up to rescaled radius $M^{1/12}$ the integrated error is bounded by $O_T(M^{-1/2})$ times Gaussian moments before the Jacobian. Outside, the preceding modulus estimate gives a negligible tail. This proves (2).

For $x/L\to\gamma\in(0,1)$ decompose $B_u$ by the block count $b_0$. In the numerator sum over $M,j,u,b_0$ with
$$
n_1=x-u-j,\qquad n_2=L-M-b_0-n_1 .
$$
These are exactly the conditions that the chosen tile covers $x$ at the specified offset and the total physical length is $L$. Counts on each interval have distributions of sums of independent Bernoulli variables, by diagonalizing their counting determinant. Their means differ from $rm_i$ by $O_T(1)$ even at the ends. Hoeffding bounds therefore discard all terms outside $|n_i-rm_i|\le C_T\sqrt{L\log L}$ with total error $o(1)$ for a large constant, even summed over the polynomially many choices, since the insertion commutes with the outside counts. In the remaining window $j=x/a+O_T(\sqrt{L\log L})$ and $M=L/a+O_T(\sqrt{L\log L})$. The errors in (2) sum to $o(1)$. The Gaussian sums give $c_*/a$ in the denominator and $c_*\tau(B)/a^2$ per insertion in the numerator. In detail the denominator residual is $L-aM$, the numerator residuals are $x-u-aj$ and $L-aM-(x-u-aj)+O(1)$. Their absolute Jacobians are $a$ and $a^2$. The variances can be frozen at the central lengths with relative error $o(1)$ in the Gaussian weights since $(\log L)^{3/2}/\sqrt L\to0$. Rescaling centered indices by $\sqrt L$ gives ordinary Gaussian Riemann sums. Summing block sectors and offsets gives (1). Nonneutral single insertions have zero mean. This proves the local limit and its translation invariance.
## 3. A uniform upper bound on spatial lengths

Write $\lambda=\sqrt T$. At small $T$ there are constants independent of $T$ with
$$
|F_{ij}|\le C\lambda e^{-c\lambda|i-j|}. \tag{3}
$$
To see this, shift the Fourier contour by $\pm c\lambda$. In the part $|k|\ge C_0\lambda$, the real part of $\varepsilon(k+iy)$ is at least $c_0 k^2-C_1 y^2$, so the exponential in the numerator is small for large fixed $C_0$. In the remaining part take $c$ so small that $|\beta\operatorname{Im}\varepsilon|\le 1$ throughout the strip there. This keeps the denominator away from zero. The shifted symbol has integral of its modulus $O(\lambda)$.

**Two neutral fields.** Choose a mark the same fixed distance before each field, with offsets $u,v$ respectively. For a positive physical separation $l$ and compressed mark separation $m$, the constraint is
$$
l=m+N_{[j,j+m)}+v-u .
$$
Apply (1) to the two-point function. For large $m$, the left insertion conserves the count in the displayed interval and the right insertion is beyond it, because each mark precedes its field. Expand the generating function in $z^l$, initially $|z|<1$. Up to finitely many separations its form is
$$
a^{-1}\sum_{u,v} z^{v-u}\sum_{m\ge m_0} z^m
\tau\left(A_u(z)z^{N_{I_m}}B_v(z)\right). \tag{4}
$$
Here $I_m$ is the gap between fixed endpoint blocks, of length $b=m-O(1)$ with constant offset, and the finite endpoint count factors are absorbed in $A_u(z),B_v(z)$. These are neutral polynomial matrices with the same endpoint insertions as in (1) at $z=1$. Equation (4) follows by summing over all candidate positions of the second mark and both its offsets. On each configuration exactly one choice matches the physical site. Terms omitted for bounded $m$ affect only finitely many coefficients.

Away from a fixed small neighborhood of $1$ on the unit circle, each expectation in (4) is $O(e^{-c_\delta r b})$. Indeed expand the endpoint matrices in the block unitaries of Section 2, use the determinant estimate there, and retain the gap contribution $(1-\|F\|)\operatorname{Tr}F_{I_m}|1-z|^2$ in the trace deficit. For $1\le |z|\le 1+c'\lambda$ the same bound with a smaller constant persists, even after multiplication by $z^m$, on arcs $|1-z/|z||\ge\delta$. To see this, restrict to the finite union of blocks and gap. Replacing the gap phase by $z$ changes $G$ in operator norm by at most $|z|-1$, so the trace bound for $G^\dagger G-1$ changes by $O((b+1)(|z|-1))$. Use $r\asymp\lambda$ and decrease $c'$. The analogous estimate just inside the circle also holds in a sufficiently thin annulus.

Near $1$ write
$$
D_b(z)=\det(1+(z-1)F_{[1,b]}),\qquad h(z)=\langle\log(1+(z-1)f)\rangle .
$$
For $|z-1|\le 3\delta$ with sufficiently small fixed $\delta$,
$$
\log D_b(z)=b h(z)+E(z)+O_T(e^{-c_1\lambda b}), \qquad E(1)=0. \tag{5}
$$
Here is a proof controlling the radius. The trace of the $p$th power is a sum over closed walks of $p$ steps with a product of kernel entries. A walk of span $w$ has $(b-w)_+$ translates. The $b$ part gives $b\langle f^p\rangle$, the $-w$ part a constant and the excess $(w-b)_+$ an exponentially small remainder. In fact the step weights have bounded exponentially weighted sum by (3) at some exponent $2c_1\lambda$. The tail with span above $b$ and weight at most $w$ is bounded by $C_T C_2^p e^{-c_1\lambda b}$ since span is bounded by total absolute length. The trace-log series then gives (5) with analytic $E$. Also $h(1)=0$, $h'(1)=r$ and $|h(z)|\le C\lambda|z-1|$.

To add endpoints factor the bare counting determinant out of the full one. For endpoint unitaries the remaining determinant is on a fixed number of sites with entries formed from the endpoint restriction of
$$
(1+(z-1)F P_{I_m})^{-1}F ,
$$
where $P_{I_m}$ denotes the gap projection. Its Neumann paths have the same weighted bound as in (5). A cross entry must traverse the gap and the error replacing a same-end gap by a half-line must reach the far end. Both are $O_T(e^{-c_1\lambda b})$, reducing $c_1$ or $\delta$ if necessary. Thus the expectation in (4) equals
$$
e^{m h(z)}\left(H_{uv}(z)+O_T(e^{-c_1\lambda m})\right),
\quad H_{uv}(1)=\tau(A_u(1))\tau(B_v(1)).
$$
The amplitudes are analytic and include the fixed length offsets and $E$. The decay exponent and domain can be chosen independent of the fixed supports. First decrease $\delta$, then $c'$, so the error series with $z^m$ converges for $|z|\le1+c'\lambda$ near $1$. The leading series continues with denominator $1-ze^{h(z)}$. Its only zero there is $1$, simple, since $|z(e^{h(z)}-1)|\le C\lambda|z-1|$ and the derivative of $ze^{h(z)}$ at 1 is $a$. These continuations agree with (4) on the inside and with the arc series on the overlaps. By (1) the coefficient of $1/(1-z)$ in (4) is exactly $\omega(A)\omega(B)$, with one factor $1/a$ from rooting and one from the pole. Subtracting the disconnected part gives analyticity through a circle of radius $1+c''\lambda$. Cauchy's bound proves the claimed length estimate.

**Opposite nonzero charges.** Decompose field matrices into matrix units changing rod count by a definite integer. Total nonzero charge vanishes by symmetry. For opposite changes $k,-k$, $k\ne0$, the unchanged word of rods wholly in the separating gap changes its ordered indices by $k$. A nonzero trace with the Gibbs matrix requires the complete ordered color lists to agree. Thus, for a gap word of length $b$, its entries at distance $|k|$ agree wherever both occur. At most $2^{|k|}$ assignments survive out of $2^b$, with an immaterial constant for a fixed number of boundary sites.

More explicitly the local matrix unit product is a partial bijection between tilings. For each surviving transition bound the modulus of the Gibbs entry by half the sum of the two diagonal entries by positivity. Both the domain and image sums have the same periodicity condition on the unchanged gap word. Diagonal probabilities at fixed positions are uniform in colors. Therefore the answer is bounded by a fixed constant times $\omega(2^{-N_{\rm gap}})$. For a physical gap of length $l-O(1)$ one can take the first $\lfloor l/2\rfloor-O(1)$ complete compressed tiles after its initial covering tile. They lie inside the gap because each has length at most two. By (1), dropping the offset projector if needed, the bound is at most a constant times
$$
\det(1-F_{[1,\lfloor l/2\rfloor-O(1)]}/2)
\le C e^{-r l/4}.
$$
One may apply (1) here by marking the beginning of the gap and reading successive tiles, a diagonal finite-window operation for each $l$. This finishes the bound on $\xi$.
## 4. A moving-window covariance in physical coordinates

Use smooth compactly supported real test functions. Write
$$
D_{x,n}(\phi)=n^{-1/2}\sum_y\phi((y-x)/n)(n_y-d).
$$
The key limit in the actual bulk state is, for $0\le s\le1$,
$$
\lim_{n\to\infty}\omega\!\left(D_{0,n}(\phi,ns)D_{0,n}(\psi)\right)
=a^{-3}\left\langle f(k)(1-f(k))
\int_{\mathbb R}\phi(y+a s\varepsilon'(k))\psi(y)\,dy\right\rangle . \tag{6}
$$
Here a time argument means Heisenberg evolution of the field. The order of the operators in (6) matters before taking the limit. We prove the formula by an auxiliary unrestricted compressed calculation and a spatial averaging argument. No dynamical hydrodynamic ansatz is needed.

### A. Removing the random positions in thermal mean square

Use an auxiliary open compressed chain of length $M=\lceil n^{5/4}\rceil$, law $\tau_M$ and uniform colors, with physical length $M+N$ in each sector. Denote its expectation by $\mathbb E_M$. This mixture is stationary under the physical Hamiltonians because its restriction at each count is proportional to the corresponding Gibbs matrix. All operators here preserve $N$. Use integer physical centers $x$ in $J=[M/4,M/2]$, or in any fixed slightly larger interval bounded away from $0,M$. Uniformly in these centers,
$$
D_{x,n}(\phi)=\frac{1}{a\sqrt n}\sum_{j=0}^{M-1}
\phi((aj-x)/n)(\eta_j-r)+o_{L^2(\mathbb E_M)}(1). \tag{7}
$$
The norm here is $\mathbb E_M(O^\dagger O)^{1/2}$.

Indeed replace the profile throughout each tile by the value at its start. The error is $O(n^{-1/2})$ since only $O(n)$ sites contribute. The resulting tile weight is $\eta_j-d(1+\eta_j)=(\eta_j-r)/a$. Let $S'_j=\sum_{i<j}(\eta_i-r)$ and $Z=\max_{0\le j\le M}|S'_j|$, so $X_j=aj+S'_j$. By the Bernoulli count estimates in Section 2 and a union bound, $\|Z\|_4=O_T(\sqrt{M\log M})$ and $Z>n$ has superpolynomially small probability. On $Z\le n$, Taylor expansion about $aj$ gives a second-order remainder bounded by $C Z^2/n^{3/2}$ since only $O(n)$ terms meet the enlarged support. For the first-order term use
$$
2S'_j(\eta_j-r)=(S'_{j+1})^2-(S'_j)^2-(\eta_j-r)^2 .
$$
Partial summation against $\phi'((aj-x)/n)$, whose total variation is bounded, gives $O((Z^2+n)/n^{3/2})$. All quantities are polynomially bounded on the exceptional event. Since $M\log M=o(n^{3/2})$, (7) follows. Both fields have bounded thermal $L^2$ norm, by (7) and the free variance formula $\operatorname{Tr}F_M W(1-F_M)W$ for a real diagonal weight $W$, with exponentially small centering error. Stationarity transfers (7) to time $ns$. Cauchy–Schwarz thus replaces both fields in the ordered covariance at cost $o(1)$.

### B. Free calculation

The weighted sites lie a distance comparable to $M$ from the compressed ends. One may replace the open chain by the infinite one in this covariance. In the one-particle exponential series the terms that reach the boundary require order $\gtrsim M$ whereas time is at most $n$. The tail is smaller than any inverse power of $M$ by the factorial. Equivalently truncate at a sufficiently small multiple of $M$, and use the exponentially small image errors in $F_M$ on the retained region, multiplied by at most $e^{O(n)}$ from the series. The polynomial number of matrix elements in the weighted sums is harmless.

For the infinite chain Wick contraction yields the double integral in $dk\,dk'/(2\pi)^2$ of
$$
\frac{f(k)(1-f(k'))}{a^2 n}
e^{ins(\varepsilon(k)-\varepsilon(k'))}
\left[\sum_j\phi((aj-x)/n)e^{i(k'-k)j}\right]
\left[\sum_l\psi((al-x)/n)e^{-i(k'-k)l}\right].
$$
Choose $k'-k$ modulo $2\pi$ in $[-\pi,\pi]$ and set it to $aq/n$. Each bracket divided by $n/a$, after removing the opposite center phases, tends to $\int\phi(y)e^{iqy}\,dy$ or $\int\psi(y)e^{-iqy}\,dy$ respectively. The phase-removed Riemann sums are uniform in the mesh offset. Summation by parts bounds each normalized bracket by $C_m(1+|q|)^{-m}$ for every fixed $m$. The time phase tends to $e^{-iasq\varepsilon'(k)}$. Dominated convergence and Fourier inversion give the right side of (6), with the two $1/a$ factors of (7) and one mesh factor $1/a$. This is uniform for $x\in J$.

### C. Transfer to the infinite physical Gibbs state

The auxiliary calculation alone would not justify (6), since fixing the physical volume conditions the free gas. Here is the transfer.

Shift both profiles by the same large fixed distance in their macroscopic variable. This does not change either side of (6) by translation invariance. With this choice one can replace the product on the left by a translated, neutral, local matrix $O_x$ supported in $[x+3,x+C n]$ at exponentially small norm error. Indeed truncate the Hamiltonian for the first field to this interval, leaving a buffer larger than the finite-range Lieb–Robinson speed times $n$ plus $n$ around its initial support. Both the full and truncated dynamics preserve the constraint term by term. The polynomial factors from the weights do not affect the error. The same truncation works in every auxiliary sector for all interior centers considered below. The operator norm of $O_x$ is $O(n)$ and
$$
\mathbb E_M(O_x^\dagger O_x)\le C_T n ,
$$
using the $O(\sqrt n)$ norm of the first field and (7) for the second.

First average $\mathbb E_M(O_x)$ over deterministic integer $x\in J$. Replace the interval of summation by the union of tiles with $aj\in J$, using the indicator of membership on the **left** of $O_x$ inside the expectation. This step does not assume that $O_x$ is diagonal. To bound the difference let $j_-,j_+$ be the first and one past the last selected tile indices. Membership differs from deterministic membership only when an endpoint $X_{j_\pm}$ deviates across $x$ from its nominal position, up to bounded rounding. The difference of indicators times $O_x$ in expectation is bounded by $C_T\sqrt n$ times the square root of that probability by Cauchy–Schwarz. Summing the two square-root tails over $x$ costs $O_T(\sqrt M)$ by the prefix count Hoeffding estimates. Only centers from $j_-$ to $2j_+$ or in $J$, up to rounding, need be included. These stay in a fixed interior fraction of $[0,M]$ since $a>1$ at fixed $T$, so (7) and the truncation hold there too. The resulting error divided by $|J|$ is $O_T(\sqrt{n/M})=o(1)$.

Now sum first over the selected $j$ and offsets $u$. For each $j$ and $u$, summing the projectors $\mathbf 1_{\{X_j+u=x\}}$ times the valid-offset projector and $O_x$ over $x$ gives exactly the anchored pullback of Section 2. Indeed the prefix and the covering tile lie outside the action of $O_x$, and their values determine its relative position. After tracing the colors this is $\tau_M(B_{u,j})$, a translate of the block used for (1), with support $O(n)$ and norm $O(n)$. It differs from $\tau(B_u)$ by $o(1)$ uniformly here. To check uniformity, expand into occupation matrix units on the block, express each by creation, annihilation and site projectors, and use Wick's rule. There are at most $e^{O(n\log n)}$ terms including pairings, each product changes by at most $O(n)e^{-c_T M}$ from the image estimate. The block is neutral so exterior fermion strings cancel. Since $M/(n\log n)\to\infty$ the error vanishes.

There are $|J|/a+O(1)$ selected tiles. Rounding here costs $O(n/M)$ even using just the operator norm. Thus the deterministic average equals $\sum_u\tau(B_u)/a+o(1)=\omega(O_0)+o(1)$ by (1) applied for each fixed $n$. Combining A–C proves (6). This uses the physical thermodynamic limit for each observable separately and only then sends $n$ to infinity.
## 5. From a moving covariance to two fixed local probes

We need only elementary response theory here. For Hermitian $A,B$ use
$$
\mathcal K(A,B)=\int_0^1 \operatorname{Tr}\rho^{1-v}A\rho^v B\,dv .
$$
Differentiating the integrand in $v$ gives
$$
\partial_t\mathcal K(A(t),B)=-i\beta^{-1}\operatorname{Tr}\rho[A(t),B].
$$
Moreover
$$
|\mathcal K(A(t),B)-\operatorname{Tr}\rho A(t)B|
\le \beta\|[H,A]\|\,(\operatorname{Tr}\rho B^2)^{1/2}. \tag{8}
$$
Indeed in the energy basis the logarithmic mean of two weights $p_i,p_j$ differs from $p_i$ by at most $|p_i-p_j|\le\beta |E_i-E_j|(p_i+p_j)/2$. Apply Cauchy–Schwarz with those symmetric weights. For $A=D_{0,n}(\phi)$ the commutator norm is $O(n^{-1/2})$ since a hop moves a left end one site, giving the finite difference of the two weights. For $B=D_{0,n}(\psi)$ the bulk second moment stays bounded by (6) at zero time. One can integrate the finite-volume identity and use (8) at both endpoints before passing to the bulk. Real-time local convergence is uniform on each fixed compact time interval by finite-range locality, and $n$ is fixed in this passage.

Take $c<c'<2a$ with $c>0$. Choose nonnegative smooth bumps $\psi$ near zero and $\phi$ near $c'$, positive there, with their supports separated to the right by more than $c$. The right side of (6) is zero for $s=0$ and strictly positive for $s=1$, since $a\varepsilon'(k)=2a\sin k$ reaches $c'$ and $f(1-f)>0$ on an open neighborhood. By (8) the absolute time integral of the commutator expectation of these windows from 0 to $n$ is bounded below by a positive constant at fixed $T$ for all large $n$. The sum of absolute products of window coefficients is $O(n)$, and the integration length is $n$. Translation invariance therefore supplies a separation $x>cn$ and a time $0\le t\le n$ with
$$
|\omega([n_x(t),n_0])|\ge c_{T,\phi,\psi}n^{-2}. \tag{9}
$$
Only existence of one such spacetime point per scale is needed. This is a statement about the **same** two single-site observables at every scale.

### Gibbs regularization and the spin observable

In a finite box put $\|K\|_{\rm reg}=\|\rho^{1/4}K\rho^{1/4}\|_{\rm HS}$. Hilbert–Schmidt Cauchy–Schwarz against $\rho^{1/2}$ gives $|\operatorname{Tr}\rho K|\le\|K\|_{\rm reg}$. Multiplying $K$ on the left or right by a spin costs at most
$$
B_T=\sup_{L,x,\pm}\|e^{\pm\beta H/4}S_x e^{\mp\beta H/4}\|
$$
in this norm, unchanged under real-time evolution of the spin. This number is finite. Group three physical sites into a block and absorb on-site terms into the neighboring bonds of norm at most $J$. A nested commutator of order $k$ acting initially on an interval of $\ell$ blocks with $g$ interval growth steps has at most $\binom{k}{g}2^g(\ell+g)^{k-g}$ possible bond histories. The remaining steps use interior bonds. Each history costs at most $(2J)^k$ times the original norm. Summing at complex time $w$ gives a factor at most
$$
\sum_{g\ge0}\frac{(4J|w|)^g}{g!}e^{2J|w|(\ell+g)}
=\exp(2J|w|\ell+4J|w| e^{2J|w|}).
$$
The bound holds on the ambient chain and its invariant sector. This argument also proves existence of the regularized limit at fixed $x,t$, by writing the trace as $\operatorname{Tr}\rho(\rho^{-1/2}K^\dagger\rho^{1/2})K$ and approximating each complex-time local factor by a finite nested series before using Section 2.

Expand $[U^2,V^2]$ by two product rules with $U=S_x(t)$ and $V=S_0$. Each of the four terms contains $[U,V]$ and two extra factors. Thus
$$
\sqrt{C_n(x,t)}\le 4 B_T^2\sqrt{C_S(x,t)}.
$$
Together with (9) this proves the polynomial witness for both probes. If $v<2a$, choose $c$ between $\max(0,v)$ and $2a$. The alleged exterior bound at these points is at most $K(T)\exp[-\mu(T)(c-\max(0,v))n]$, a contradiction for every fixed sufficiently small $T$. Finally $T\xi(T)=O(\sqrt T)$, proving the negative answer for the specified model.

## 6. What changed relative to the earlier example

In [#272](https://github.com/OpenRSI-Foundation/physics-commons/issues/272) the compressed and physical charge sites coincide, the scattering factor at fixed color order is constant and a pointwise Bessel estimate applies. Its spin-square comparison is reused in Section 5. Here neither a single physical density nor the physical Gibbs volume can be replaced by its free counterpart without proof. The additional work is the physical Gibbs rooting, spatial-length estimate and transfer in Sections 2–4. The velocity obstruction $2(1+r)$ is strictly above the free single-particle band speed 2 at each fixed low positive temperature. The price is a weaker sequence lower bound, sufficient for the quantifiers of the question. See [scope and references](../review.md).

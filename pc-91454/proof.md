# The first spacing of the split Dicke pulse

Denis Titov · PC-91454

For [PC-91454](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91454) the answer is **yes**. Write $K_j=j(j+1)$ and
$$
 r_j=(K_j-1+\sqrt{K_j(K_j-2)})^{-1},\qquad
 D=\frac{4\sqrt{6\pi}}{e}\prod_{j\ge2}(1-r_j^2).
$$
For each fixed $i\ge1$, as $N=2n\to\infty$,
$$
 \sqrt N\,\lambda_i\longrightarrow D,\qquad
 N(\lambda_i-\lambda_{i+1})\longrightarrow 4\sqrt3\,D .
$$

**Comparison.** X. Zhang and Z. Cui, [Time entanglement in a split Dicke pulse](https://github.com/DelicateNorman/dicke-schmidt-gap/blob/4441a12f3198f10a6889d34dbb041d9b6cdcef5e/proof.pdf), [proposal #14234](https://github.com/OpenRSI-Foundation/physics-commons/issues/14234), derive the leading value, mesoscopic counting law and candidate spacing. We start from their positive diagonal representation (§3). The new argument resolves individual spacings by separating translation and shape, retaining an unknown common peak shift, and comparing the top band with a harmonic oscillator. We derive the normalization again. The proof uses no hypothesis about local regularity of the spacings.

## 1. Diagonal probability and translation coordinates

Let $T$ have the stated symmetric wavefunction as kernel, so $\rho=T^2$. For the survivor count $v_x(t)=\#\{i:x_i>t\}$, the ratio of $T(x,y)$ to the geometric mean of its diagonal values is
$\exp(-\|v_x-v_y\|_2^2/2)$ by the minimum identity for $|x_i-y_j|$. This is a positive definite Gaussian kernel. Factoring out the diagonal square roots identifies $T/\operatorname{tr} T$ with the integral operator of this ratio on the normalized diagonal law. Work on the ordered chamber, equivalent to symmetric functions. The diagonal is $\sqrt{(2n)!}\exp(-\sum x_i-2\sum_{i<j}|x_i-x_j|)$. Integrating the ordered gaps gives
$$
 t_n=\operatorname{tr}T=2^n n!/\sqrt{(2n)!}\sim(\pi n)^{1/4}.
$$
This trace identity also follows by the unit-norm Gaussian feature representation and integrability of the diagonal. With time multiplied by $2n$, the ordered positions have law
$$
 S_i=\sum_{j\le i}a_j E_j,\qquad a_j=\frac{n}{(j-1/2)(n+1-j)}
 =\frac{n}{n+1/2}\left(\frac1{j-1/2}+\frac1{n+1-j}\right),
$$
where the $E_j$ are independent rate-one exponentials. Use the ascending count instead of the survivor count, and extend it by zero to the left. The ratio is now $\exp(-\|\text{count difference}\|_2^2/(4n))$ on the real line.

Write
$$
 h=n^{-1/2},\quad m=\lfloor n^{2/5}\rfloor,\quad b=\lfloor n/2\rfloor,\quad
 z=S_b-\mathbb E S_b,\quad
 \delta=\sum_{m<j\le b}a_j(E_j-1).
$$
At large $n$ we have $1<m<b$. The shape relative to the median is given by
$C_n(t)=\#\{i:S_i-S_b\le t\}$. Replace it for now by $\widetilde C_n=\max(C_n,m)$ on the whole line. This clipped shape depends only on marks $\omega=(E_j)_{j>m}$ with product law $\mathbb P_n$. In §2 we prove that clipping changes the operator of the ratio **divided by $h$** by $o(h)$ in norm. This accuracy matters for a first spacing.

Let $p_n$ be the density of $\sum_{j\le m}a_j(E_j-1)$. The density of the early sum is taken to vanish outside its support. The joint law of $(z,\omega)$ is $p_n(z-\delta)\,dz\,d\mathbb P_n$. The clipped kernel depends only on these coordinates, so discarding the orthogonal complement of functions of these coordinates discards only zeros. On $L^2(dz\,d\mathbb P_n)$ the resulting operator divided by $h$ is
$$
 p^{1/2}\mathcal K_n p^{1/2},\quad p=p_n(z-\delta),\quad
 \mathcal K_n(z,z')=h^{-1}A_n((z'-z)/h), \tag{1}
$$
where $A_n(u)$ is the mark kernel
$$
 A_n(u;\omega,\omega')=
 \exp\left(-\frac1{4n}\int
 |\widetilde C_n(t;\omega)-\widetilde C_n(t-hu;\omega')|^2\,dt\right).
$$
Here and below the possible zero-density subspace is harmless. The translation operator $\mathcal K_n$ is positive by the same Gaussian representation, subtracting a fixed step with plateaus $m,n$ to make individual functions square integrable.

## 2. Count estimates, clipping and convergence

Put $q(t)=(1+e^{-t})^{-1}$ and $w(t)=q'(t)$. All fixed finite moments below are uniform for large $n$. For $p\ge2$,
$$
 \|C_n(t)-n q(t)\|_{L^p(\mathbb P)}
 \le C_p\begin{cases}
 1+\sqrt{n\min(q(t),1-q(t))},&|t|\le\log n,\\
 \exp[-c_p(|t|-\log n)],& |t|>\log n .
 \end{cases} \tag{2}
$$
Here the probability includes the early marks. To verify this set $r_i=\min(i,n+1-i)$ and $t_i=\log(i/(n+1-i))$. Subtraction of harmonic sums gives
$|\mathbb E(S_i-S_b)-t_i|\le C/r_i$ (the prefactor error is $O((1+\log(n/r_i))/n)$). The sum of squared coefficients from $i$ to $b$ excluding the smaller index is $O(1/r_i)$. Consequently
$\|S_i-S_b-t_i\|_a\le C_a/\sqrt{r_i}$ for every fixed $a\ge2$, by expansion of even centered moments. These errors also have uniformly bounded small exponential moments of their absolute values, by the exponential product formula.

Compare the count with that of the $t_i$, which differs from $nq(t)$ by at most one. By the triangle inequality in $L^p$ the indicator errors cost at most the sum of $C_{p,A}(1+\sqrt{r_i}|t-t_i|)^{-A}$ for any fixed $A$. When $|t-t_i|\le1$, $r_i$ is comparable to $r=(n+1)\min(q(t),1-q(t))$ and adjacent spacings are bounded below by $c/r$. These terms sum to $O_p(1+\sqrt r)$. The others sum to $O_p(1)$ by taking $A>4$. Outside $[-\log n,\log n]$ the deterministic count is at the corresponding plateau, except possibly at equality. Taking the geometric mean of the moment bound and the exponential tail bound for each indicator gives the second line, including the exponentially small deterministic discrepancy.

Write $Z_n=(C_n-nq)/\sqrt n$ and $\widetilde Z_n=(\widetilde C_n-\max(nq,m))/\sqrt n$. By Minkowski applied to their squares, (2) gives bounded moments of every fixed order for their spatial $L^2$ norms. Their squared spatial tails outside $[-L,L]$ go to zero in expectation uniformly as $L\to\infty$ for large $n$.

For either count the deterministic comparison profile $Q_n=q$ or $\max(q,m/n)$ satisfies
$$
 \|Q_n-Q_n(\cdot-a)\|_2\ge c\min(|a|,\sqrt{|a|}).
$$
Use a central interval for small shifts and the intervening plateaus for large shifts. By the reverse triangle inequality, (2) and arbitrary moment bounds, both overlap kernels have $L^p$ norm in the independent marks bounded by $C_{p,A}(1+|u|)^{-A}$ for any $A$ and finite $p$. Indeed for $|u|\ge1$ the deterministic distance after multiplication by $\sqrt n$ is at least $c\sqrt{|u|}$.

**Cost of clipping.** For this comparison retain marks $E_j$, $j\ge2$, using just $E_1$ to generate $z$. Its conditional density is bounded uniformly. After passing to Lebesgue measure in $z$, the operator norm error in (1) is at most a constant times the integral in $u$ of the $L^2$ error of the two overlap kernels in the independent marks. This is the HS bound in the marks followed by the translation triangle inequality. For $|u|>n^{1/40}$ the preceding rapid decay suffices. Otherwise $|hu|=o(1)$. With probability $1-O_A(m^{-A})$ both $m$-th positions relative to their medians, including the shift, are below $t_*=\log(m/n)+2$, by the order-statistic moment estimate. Above $t_*$ clipping then makes no change. Below it the squared count difference only decreases. The $L^2$ norm of its original integral divided by $n$ is bounded by
$$
 C\left(\frac{m+\log n}{n}+u^2(m/n)^2\right)
$$
by integrating (2) squared with $p=4$ and using $|q(t)-q(t-hu)|\le C|hu|e^t$. Since the exponential is Lipschitz on nonpositive arguments and the kernels are bounded by one on the exceptional event, the integrated error is $o(h)$, as claimed. Keeping the extra marks in the clipped operator gives exactly the same nonzero spectrum as integrating them out in (1).

**Shape limit.** In spatial $L^2$,
$$
 \widetilde Z_n\ \Rightarrow\ Z(t)=-w(t)\int_{1/2}^{q(t)}
                 \frac{dB(p)}{p(1-p)}, \tag{3}
$$
with a standard Brownian motion $B$ on $[0,1]$. On any compact subinterval of $(0,1)$ the centered quantiles $\sqrt n(S_{\lfloor np\rfloor}-S_b-\log(p/(1-p)))$ converge to the integral in (3). Indeed partial-sum convergence of the centered $E_j$ and summation by parts with the smooth weights $1/[p(1-p)]$ give this assertion, the deterministic centering error being $O(n^{-1/2})$ there. Linear interpolation has vanishing scaled mesh error since the maximum of the $E_j$ is $O_{\mathbb P}(\log n)$. Inverting on compact time intervals gives (3) there by the derivative of the logistic quantile, with the count rounding error at most $1/\sqrt n$. For instance, writing $Q(p)=\log(p/(1-p))$ and $Y_n(p)$ for the scaled interpolated quantile error, the inverse $p_n^\#(t)$ obeys
$\sqrt n(p_n^\#(t)-q(t))=-w(t)Y_n(q(t))+o_{\mathbb P}(1)$
uniformly there. This follows by Taylor expansion of $Q$ and stochastic equicontinuity of $Y_n$, after using tightness of its supremum on a slightly larger compact interval. Clipping is inactive on such intervals with probability tending to one. The tail estimate following (2) completes the argument.

We can realize the laws in (3) on a common probability space with almost sure $L^2$ convergence, by the representation theorem for weak convergence on separable metric spaces. Attach marks with their conditional laws if necessary. Lifting mark operators to this space adds only zero subspaces. For fixed $u$, translations are continuous in $L^2$ and
$\sqrt n[Q_n-Q_n(\cdot-hu)]\to u w$ in $L^2$, by convergence of the clipped derivatives to $w$. Thus $A_n(u)$ converges in HS norm to the kernel
$$
 \exp(-\|Z-Z'+uw\|_2^2/4).
$$
Dominated convergence with the rapid decay above gives convergence of the Fourier transforms in HS norm uniformly in real frequency, also after every fixed number of frequency derivatives.

## 3. A simple band and its curvature

The symbol of $\mathcal K_n$ at scaled frequency $k$ (physical frequency $k/h$) is $B_n(k)=\int e^{iku} A_n(u)\,du$. It is compact, self-adjoint and positive by (1) and Fourier transformation. In the limit decompose $Z$ along $w$ and orthogonally to it. Since $\|w\|^2=\int_0^1 p(1-p)dp=1/6$, Gaussian integration gives, up to a unitary multiplication by a phase depending on the component along $w$,
$$
 B_\infty(k)\simeq \sqrt{24\pi}\,e^{-6k^2}
       \left[\exp(-\|Z_\perp-Z'_\perp\|^2/4)\right]. \tag{4}
$$
The bracket denotes an integral operator. Its maximal eigenvalue is simple by compactness and its strictly positive kernel (taking absolute values strictly improves any sign-changing real maximizer).

Let $\kappa_n=\|B_n(0)\|$, $\mathcal L_n=\mathcal K_n/\kappa_n$. The triangle bound by the positive kernel at zero gives $\|\mathcal L_n\|=1$. On $|k|\le k_0$ for sufficiently small fixed $k_0$, its symbol has a simple top eigenvalue $b_n(k)$ and smooth normalized eigenvector $e_n(k)$, with
$$
 b_n(k)=1-(6+o(1))k^2+O(k^4).
$$
Indeed the transformation $k\mapsto-k$ conjugates the kernel. Uniform derivative convergence from §2 and a resolvent circle around the top eigenvalue in (4) give the expansion and uniform bounds on the eigenvector derivatives, taking the normalized spectral projection of $e_n=e_n(0)$ and choosing $e_n$ real positive. All other eigenvalues there, and all eigenvalues outside this band, are bounded by $1-c$ with fixed $c>0$. For the latter use uniform convergence on the entire frequency axis and (4).

We also need $\|e_n\|_4+\|e'_n(0)\|_4=O(1)$ in the marks. The kernels $B_n(0),B_n'(0)$ have bounded $L^4$ norm in both marks by §2, hence map $L^2$ to $L^4$ boundedly. Use the eigenvector equation and its derivative, with the uniform $L^2$ bounds just obtained.

## 4. The common peak

The densities $p_n$ converge uniformly with their first four derivatives to the density of $-\log G$ translated to have mean zero, $G$ of gamma law with shape $1/2$ and rate one. In fact the centered exponential series converges in mean square to $\sum_{j\ge1}(E_j-1)/(j-1/2)$ by coefficient convergence in $\ell^2$. The centered gamma logarithm has this characteristic function by the Euler product for gamma (or by twice differentiating the logarithms and matching value and mean at zero). The first eight factors of the characteristic function bound its modulus by $C(1+|\xi|)^{-8}$ uniformly. Fourier inversion proves the smooth convergence.

Write $p_*=\max p_n$, $V_n=1-p_n/p_*$. In the limit the density before recentering is $\pi^{-1/2}\exp(-x/2-e^{-x})$, with maximum $(2\pi e)^{-1/2}$. Thus $p_*\to(2\pi e)^{-1/2}$, and $V_n$ has a unique global minimum 0 at $x_n$ for all large $n$. Its second derivative there tends to $1/2$. Off any fixed neighborhood the potential is uniformly bounded below. Define
$$
 V(z,\omega)=V_n(z-\delta),\quad
 U(z)=\mathbb E[|e_n|^2 V(z,\cdot)],\quad
 c_n=\min U,\qquad U(z_n)=c_n .
$$
Here $e_n$ denotes the mark eigenvector, and $z_n$ is a scalar. With $\sigma=m^{-1/2}$ we have $\|\delta\|_a=O_a(\sigma)$ for every fixed finite $a$ by the centered moment estimate. The same moment orders hold under $|e_n|^2d\mathbb P_n$ by Hölder. In particular $U$ and its first two derivatives differ from $V_n$ and its derivatives by $O(\sigma)$. Thus $z_n$ is unique for large $n$, $|z_n-x_n|=O(\sigma)$ and $0\le c_n=O(\sigma^2)$ by testing $x_n$. We will keep $c_n$ intact since $\sigma^2$ exceeds $h$.

For fixed $\eta>0$ introduce
$$
 U_\eta(z)=\mathbb E\left[|e_n|^2\,\frac{\eta V(z,\cdot)}{\eta+V(z,\cdot)}\right].
$$
Both $U$ and $U_\eta$ satisfy, writing $U_\circ$ for either,
$$
 \begin{split}
 U_\circ(z)-c_n &\ge c_\eta\min((z-z_n)^2,1)-O_\eta(\sigma^4),\\
 h^{-1}(U_\circ(z_n+\sqrt h\,x)-c_n)&\longrightarrow x^2/4
 \quad\text{locally uniformly}. \tag{5}
 \end{split}
$$
For $U$ this is the curvature and uniform separation already shown. The difference $U-U_\eta$ is bounded above by $\eta^{-1}\mathbb E[|e_n|^2 V^2]\le C_\eta((z-z_n)^4+\sigma^4)$ by Taylor's bound at $x_n$. Absorb the fourth power in a small fixed neighborhood and use $U_\eta\ge\eta U/(1+\eta)$ elsewhere. Crucially $\sigma^4=o(h)$.

## 5. Reduction at the first-spacing scale

The nonzero eigenvalues of (1) divided by $\kappa_n p_*$ equal those of $\mathcal L_n^{1/2}(1-V)\mathcal L_n^{1/2}$ by interchanging the two factors of a Gram operator. They are discrete away from zero by the bounded kernel on the original probability space. Consider its deficit form
$$
 \mathcal E(F)=D_0(F)+\|\sqrt V\,\mathcal L_n^{1/2}F\|^2,\qquad
 D_0(F)=\langle F,(I-\mathcal L_n)F\rangle.
$$
We prove that its $j$-th lowest level for each fixed $j$ is
$$
 c_n+h(2j-1)\sqrt{6/4}+o(h). \tag{6}
$$
Use unitary Fourier transform in $z$. At scaled frequency $k=h\xi$, project onto $e_n(k)$ for $|k|\le k_0$. Let $\phi$ have the resulting scalar Fourier coefficient there and zero outside. Write $F_{\rm out}$ for the discarded component. By §3,
$$
 D_0(F)\ge\int(1-b_n(h\xi))|\widehat\phi(\xi)|^2d\xi+c\|F_{\rm out}\|^2,\qquad
 \|\mathcal L_n^{1/2}F-e_n\phi\|^2\le C D_0(F). \tag{7}
$$
In the integral only the band is used. The second inequality follows because $\sqrt{b_n(k)}e_n(k)-e_n=O_{L^2}(|k|)$ there.

For the lower bound, $V|u|^2+\eta|u-v|^2\ge\eta V|v|^2/(\eta+V)$ pointwise. Use (7) with $u=\mathcal L_n^{1/2}F$ and $v=e_n\phi$. Then
$$
 \mathcal E(F)-c_n\|F\|^2\ge
 (1-C\eta)\int (1-b_n(h\xi))|\widehat\phi|^2+
 \int(U_\eta-c_n)|\phi|^2+
 [(1-C\eta)c-c_n]\|F_{\rm out}\|^2 . \tag{8}
$$
For small fixed $\eta$ and unit vectors with left side bounded above by $C' h$, (5) gives $\|F_{\rm out}\|^2=O_\eta(h)$. The rescaled functions $f(x)=h^{1/4}\phi(z_n+\sqrt h\,x)$ have bounded $H^1$ norms (the squared $x$ derivative norm is $h\int \xi^2|\widehat\phi(\xi)|^2d\xi$) by $1-b_n(k)\ge c'k^2$ on the band. Their tails in squared norm beyond $|x|>R$ are bounded by $C_\eta/R^2$ for fixed $R$ and small $h$ by (5). They are therefore precompact in $L^2$. For a strongly converging subsequence the liminf of (8) divided by $h$ is at least
$$
 (1-C\eta)6\int |f'|^2+\tfrac14\int x^2 |f|^2
$$
using first bounded Fourier and position windows and then exhausting the line. The possible negative part in (5) is $o(h)$. Apply this simultaneously to the first $j$ orthonormal vectors and their linear combinations along a subsequence realizing the lower limit. Their limits are orthonormal by (7) and the vanishing discarded norms. The minimum-maximum principle and then $\eta\downarrow0$ give the lower bound in (6), using the upper trials below for the preliminary $O(h)$ bound after subtraction.

For the upper bound take $f$ with smooth compactly supported Fourier transform, and lift its rescaling $\phi$ into the exact top band by $\widehat F(\xi)=e_n(h\xi)\widehat\phi(\xi)$. The kinetic term divided by $h$ tends to $6\|f'\|^2$. Put $r=\mathcal L_n^{1/2}F-e_n\phi$. The Fourier Taylor expansion gives
$$
 r=-ih\,e_n'(0)\phi'+O_{L^2}(h),\qquad \|r\|=O(\sqrt h).
$$
The Taylor bound $V\le C((z-z_n)^2+\sigma^2+\delta^2)$ and the fourth moment bounds in §3 give
$$
 \|\sqrt V r\|^2=O(h(h+\sigma^2)+h^2)=o(h),\qquad
 \|V e_n\phi\|=O(h+\sigma^2).
$$
The cross term is $O((h+\sigma^2)\sqrt h)=o(h)$. Thus the potential can be replaced by $\int U|\phi|^2$ with error $o(h)$. Equation (5) and the uniform upper bound $U-c_n\le C(z-z_n)^2$ give the oscillator potential in the limit after subtracting $c_n$ and dividing by $h$. These estimates are uniform on finite-dimensional trial spaces. Smooth frequency cutoffs approximate the first $j$ Hermite functions in oscillator form norm. This proves (6) by the variational principle for $-6\partial_x^2+x^2/4$.

## 6. Normalization and the gap

For completeness compute $\kappa_\infty=\lim\kappa_n$ in (4). Write $p=q(t)$ and $v=p(1-p)$. The unitary identification from $L^2(v\,dp)$ to spatial $L^2(dt)$ is $f\mapsto v f(p)$. Projection off $w$ removes the constant polynomial in the first space. Let $f_\ell$ be its degree-$\ell$ orthonormal polynomials. The polynomial operator
$$
 f\longmapsto -v^{-1}(v^2 f')'
$$
is symmetric by integration by parts and triangular with diagonal $\nu_\ell=\ell(\ell+3)$. Thus these polynomials are eigenfunctions and are complete by polynomial density. If $Y(p)=\int_{1/2}^p dB(a)/[a(1-a)]$, then for $\ell\ge1$
$$
 \int_0^1 Y f_\ell v\,dp=\nu_\ell^{-1}\int_0^1 v f_\ell'\,dB .
$$
This follows by integration by parts on truncated intervals and then in mean square since $v^2Y$ tends to zero at both ends. The covariances on the right are diagonal with variances $1/\nu_\ell$. Therefore $Z_\perp$ has independent Gaussian coefficients of variance $1/(K_j-2)$ for $j=\ell+1\ge2$. Dependence of the discarded component does not affect (4), whose bracket factors through the orthogonal projection.

For one coordinate of variance $s^2$, the kernel $\exp(-(x-y)^2/4)$ on its Gaussian law has top eigenvalue $2/(1+\sqrt{1+2s^2})$. Indeed inserting $\exp(-a x^2)$ gives the positive eigenfunction for $a=1/[2(1+\sqrt{1+2s^2})]$ by completing the square. This eigenvalue is $1-r_j$ for $s^2=1/(K_j-2)$. Finite products converge to the full kernel in HS norm by dominated convergence, so
$$
 \kappa_\infty=\sqrt{24\pi}\prod_{j\ge2}(1-r_j),\qquad
 \prod_{j\ge2}\frac{1-r_j}{1+r_j}
 =\prod_{j\ge2}\sqrt{\frac{(j-1)(j+2)}{j(j+1)}}=\frac1{\sqrt3}.
$$

Let $\alpha_i$ be the eigenvalues of $T$ in decreasing order. The norm estimate of §2 and (6) give for every fixed $i$
$$
 \alpha_i=t_n h\kappa_n p_* \left[1-c_n-h(2i-1)\sqrt{6/4}+o(h)\right].
$$
In particular $\sqrt N(t_n h\kappa_n p_*)^2\to\sqrt{2\pi}\,\kappa_\infty^2/(2\pi e)=D$.
Squaring gives $\lambda_i=\alpha_i^2$. The common $c_n$ cancels from the leading amplitude difference and $\sqrt N h=\sqrt2$. Hence
$$
 \boxed{\displaystyle N(\lambda_i-\lambda_{i+1})\longrightarrow
 2\sqrt2\,\sqrt6\,D=4\sqrt3\,D.}
$$
For a check of the product evaluation truncated at $J$, the ratio product before taking the limit equals $\sqrt{(J+2)/(3J)}$. Also $r_j\le1/(K_j-1)\le j^{-2}$, so omitting the factors after $J$ changes the product of $1-r_j^2$ by at most $1/(3J^3)$. Thus the leading gap coefficient is approximately $43.65934$.

No convergence rate of the shape central limit theorem was needed. Its frequency curvature converges, and the finite-$n$ peak and height are shared by both levels.

[Finite diagnostics](check.py) test constants and finite kernels. They do not replace the norm estimates and the variational limit.

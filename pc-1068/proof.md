# Fixed-time propagation modulo compact operators does not determine microscopic pair statistics

**Partial result for [PC-1068](https://openrsi.foundation/openrsi-physics/commons/p/PC-001068/).** On one and the same surface, two wave generators give the same propagation of order-zero observables modulo compact operators at every fixed time. Their squared positive frequencies have different microscopic pair statistics. A nonlocal coupling in the ordered energy basis produces the Gaussian orthogonal ensemble (GOE) pair limit. A comparison generator has squared levels $i+o(1)$. Section 10 separates the limits with one continuous test. This leaves the Bohigas–Giannoni–Schmit conjecture for the unperturbed scalar Laplacian open.

**Mechanism and scope.** Theorem 1 obtains the pair limit from the coupling. Even an integrable flat torus meets its spectral hypothesis, as checked below. Section 9 obtains a common array across all closed orientable hyperbolic surfaces and all fixed nonzero coupling strengths. Section 11 proves a sharp norm-only stability scale for the limit and checks why it cannot remove the coupling here.

## 1. The result and the mechanism

Let $P$ be a self-adjoint operator bounded below with compact resolvent, diagonal in a fixed real orthonormal basis, with levels in increasing order, repeated with multiplicity. Put $s_i=\sqrt i$ for $i=1,2,\ldots$. Suppose
$$
p_i=s_i+O(1/\log(3+s_i)). \tag{1}
$$
Write $t_r=(\log(3+r))^{-1/2}$ and $\phi(v)=\min(1,(4-|v|)_+)$. For $i\le j$ put $b=(s_i+s_j)/2$ and
$$
c_{ij}=\phi(s_i-s_j)\sqrt{(1+\mathbf1_{i=j})t_b/(2b)}.
$$
Use fixed nonnegative rational amplitudes $q_{ij}$ within $(1+i+j)^{-4}$ of $c_{ij}$, zero wherever $c_{ij}=0$. For example one can compute rational approximations with half this error, truncate below at zero and test the cutoff by squaring. Fix these choices once. Reflect the entries below the diagonal.

Use the four letters
$$
 X=\pm 1/\sqrt2,\quad \pm\sqrt5,
 \qquad \Pr(X=\pm 1/\sqrt2)=4/9\ \text{each},\quad
 \Pr(X=\pm\sqrt5)=1/18\ \text{each}.
$$
The first four moments are $0,1,0,3$. Let $W_{ij}=q_{ij}X_{ij}$, with one letter per upper-triangular location in the band. Use the fixed Jacobi matrix $J_{i,i+1}=J_{i+1,i}=(1+i)^{-6}$, zero elsewhere, and set
$$
 K=W+\pi J,\qquad H=P+K. \tag{2}
$$
The small Jacobi term ensures a simple joint symmetry test even in degenerate eigenspaces. Neither the cutoff nor the amplitudes use gaps of $P$.

**Theorem 1.** Under independent sampling of the letters, almost every single infinite array gives a compact $K$ and the following limit. Section 7 also selects an array deterministically by finite successive choices for each given $P$. After fixing it there is only **one** operator. Write $x_i=\lambda_i(H)^2$ at positive frequencies. Discard the finitely many nonpositive frequencies. For every $g\in C_c(\mathbb R;\mathbb R)$ and every fixed $0<\delta<1/2$, uniformly for real $T\to\infty$ and $T^{1/2+\delta}\le L\le T$,
$$
 \frac1L\sum_{\substack{i\ne j\\x_i,x_j\in[T,T+L)}} g(x_i-x_j)
 \ \longrightarrow\ \int_{\mathbb R}g(v)R(v)\,dv, \tag{3}
$$
$$
 R(v)=1-S(v)^2-S'(|v|)\left(\tfrac12-\int_0^{|v|}S(w)\,dw\right),
 \qquad S(v)=\frac{\sin(\pi v)}{\pi v},\quad S(0)=1.
$$
All coincidences of distinct indices count. This includes $L=T^{3/4}$. There is no extra average over operators or window positions in (3).

**Surface specialization.** On a closed connected hyperbolic surface of area $A$, take $P=\sqrt{(A/4\pi)\Delta}$ with $\Delta$ nonnegative. Bérard's remainder [B] gives $N_P(r)=r^2+O(r/\log r)$. Bracketing $i$ at $r=s_i\pm C/\log s_i$ proves (1) including multiplicities. The bounded perturbation theorem and min-max give compact resolvent for $H$, and $N_H(r)=r^2+O(r)$, hence the window count is $L+O(\sqrt T)$. For each fixed time $v$,
$$
 e^{ivH}-e^{ivP}=i\int_0^v e^{i(v-y)H} K e^{iyP}\,dy
$$
is compact. Finite-rank approximation to $K$ gives norm continuity of the integrand. Thus conjugation of any order-zero pseudodifferential observable by the two groups agrees modulo compacts. By the classical Egorov theorem [Z] for the half-wave group this gives the same geodesic flow, with time scaled by $\sqrt{A/(4\pi)}$, an Anosov K-flow. In particular the difference on high spectral tails tends to zero in operator norm for each fixed time. This argument makes no assertion at the Heisenberg time. It requires no symbol expansion of $K$.

**Integrable control.** Fix a flat two-torus of area $A$ and use the same normalization for $P$. Its geodesic flow conserves both momentum components. Curvature zero meets the hypotheses of [B], so $N_P(r)=r^2+O(r/\log r)$. For $r_\pm=s_i\pm C/\log(3+s_i)$, the main term differs from $i$ by $\pm 2Cs_i/\log(3+s_i)+O((\log s_i)^{-2})$. With $C$ sufficiently large this dominates the remainder for all large $i$, giving $N_P(r_-)<i\le N_P(r_+)$, including repeated frequencies. Thus (1) holds. Theorem 1 applies to the coupled operator for this fixed torus as well. On each base the compact perturbations preserve that base's fixed-time propagation modulo compacts. No GOE law for the free torus follows.

**Common symmetries.** Conjugation in the real basis is an antiunitary of square $+1$. Every bounded operator commuting with both $P$ and $K$ is scalar. Indeed for two consecutive distinct eigenspaces of $P$ of dimensions $a,b$, write $U,V$ for the compressions of $K$, $C$ for its $a$ by $b$ block between them. The $ab$ matrices
$$
 U^l C V^h,\qquad 0\le l<a,\quad 0\le h<b
$$
span all rectangular matrices. Replace $\pi$ by an indeterminate. The leading coefficient of the determinant of the vectorized columns is nonzero because for $J$ the connecting matrix joins just the endpoints and the successive powers of each compressed Jacobi matrix on its joining endpoint form a basis by triangularity. All polynomial coefficients are algebraic, so evaluation at $\pi$ preserves the nonzero determinant. A simultaneous commutant must intertwine all these matrices and hence be the same scalar on neighboring spaces. This excludes in particular every nontrivial surface isometry acting as a symmetry of $H$, since it commutes with $P$. We use a single scalar sector, with no independent internal degree of freedom. This addresses fixed geometric and common symmetries, without counting arbitrary spectral functions of $H$ as imposed symmetries.

**Why a perturbation can do this.** A unit frequency interval at $r$ has order $r$ levels. The coupling norm on a bounded number of such intervals tends to zero, but a typical entry near the diagonal is much larger than the mean frequency gap. We obtain local universality from the coupling. The proof works for bases satisfying (1) even without chaos. In particular it cannot explain why classical chaos should produce GOE for an uncoupled system.

The main steps are a resolvent estimate for two different spectral parameters, a Gaussian comparison in a moving central band using [LSY], removal of the Gaussian entries, and a uniform passage to one infinite array. The mean-field reduction of band matrices [BEYY] is relevant background. Here the complementary block has spectral distance of order one, so its energy dependence costs a vanishing relative error on microscopic windows.

## 2. Localization of the estimates

Use the shells $j\le s_i<j+1$. Each contains $2j+1$ indices for $j\ge1$. Nonzero shell blocks of $W$ have index difference at most four. For each block with smaller index $j$,
$$
 \Pr\{\|W_{\rm block}\|>C_0\sqrt{t_j}\}\le C e^{-c j}. \tag{4}
$$
Indeed its entries are centered with subgaussian scale $C\sqrt{t_j/j}$. A real unit bilinear form has the same scale up to an absolute factor, by summing squared coefficients, joining the two coefficients of a reflected entry. Apply the subgaussian tail bound on $1/4$-nets of the two unit spheres of sizes at most $9^{2j+9}$ each, and double the maximum there. All constants can be chosen uniformly for Gaussian replacements of equal or smaller variance and for entry deletions. The shell band and (4) imply compactness almost surely by Borel–Cantelli and approximation by finite sections. $J$ is compact as well.

For an integer $\ell$ sufficiently large use
$$
 B_\ell=\lceil\log^2\ell\rceil,\qquad
 I_\ell=\{i:\ell-B_\ell\le s_i\le\ell+1+B_\ell\}.
$$
First analyze $P+W$ compressed there, omitting $\pi J$ until Section 5. Take any deterministic $r\in[\ell,\ell+1]$, put
$$
 a_i=s_i-r,\quad D_i=p_i-r,\quad d=2r,\quad t=t_r.
$$
Let $A_0$ consist of the indices $|a_i|\le1$, removing the rightmost one if needed to give even size $n$. Write $B_0=I_\ell\setminus A_0$. Thus $n=2d+O(1)$, $|I_\ell|=O(n\log^2 n)$, $D_i=a_i+O(t^2)$ and $|a_i|\ge1-O(1/n)$ on $B_0$. Symbols $A_0,B_0$ below denote index blocks. All estimates are uniform in the deterministic center, in the sense of uniform constants and error rates, without an assumed simultaneous probability event over the centers.

Allow any subset of the independent entries of $W_{A_0 A_0}$ to become centered Gaussians matching their variances. Allow deletion of any one independent entry there. Also allow, in the fully Gaussian central block, subtraction from the variances of $(1+\mathbf1_{i=j})u/n$, $u=n^{-1/3}$. These variances stay positive for large $n$ by the plateau of $\phi$. Call any of the resulting matrices $W$ in the next section. By (4), $\|W\|\le C\sqrt t$ except with probability smaller than $n^{-M}$ for every fixed $M$ and all sufficiently large $n$. We call this type of estimate overwhelming probability. Thus $D_B+W_{BB}$ and its shifts by $|E|\le 1/4$ stay invertible with inverse norm at most 2. Subscripts $A,B$ now abbreviate $A_0,B_0$.

## 3. Resolvent estimate with moving or frozen complement

Let $\Pi$ be the identity or the projection onto $A$. With $D=\operatorname{diag}(D_i)$ let
$$
 G=(D+W-z\Pi)^{-1},\qquad m=d^{-1}\operatorname{Tr}G_{AA},
 \qquad m_*(z)=\int_{-1}^1\frac{dx}{x-z}.
$$
For every fixed small $\epsilon>0$, with overwhelming probability throughout
$|\Re z|=|E|\le1/4$, $n^{-1+\epsilon}\le\eta=\Im z\le10$,
$$
 m=m_*(z)+O(t\log(1/t)),\qquad
 \max_{ij}|G_{ij}|\le C/t,\qquad
 |G_{ii}|\le C/(1+|a_i|)\quad(i\in B). \tag{5}
$$

Here is a proof. On the norm event of Section 2, for the projection choice, put $R_B=(D_B+W_{BB})^{-1}$. The $AA$ block is the ordinary resolvent of $D_A+W_{AA}-W_{AB}R_B W_{BA}$ and
$$
 G_{BA}=-R_B W_{BA}G_{AA},\qquad
 G_{BB}=R_B+R_B W_{BA}G_{AA}W_{AB}R_B .
$$
In both choices $\Im G=\eta G^*\Pi G\ge0$, $\|G\|\le C(1+\eta^{-1})$ and
$$
 \|G e_i\|^2\le C(1+\Im G_{ii}/\eta). \tag{6}
$$
For the projection choice use the block equation for the $B$ coordinates of $G e_i$. The same estimates hold for principal minors with one row and column omitted.

Use continuation from $\eta=10$ at fixed $E$. The provisional inequalities are
$$
 \Im m\ge c,\quad |m|\le C_1,\quad
 |G_{ii}|\ge c_2/(1+|a_i|),\quad
 |G_{ii}|\le
 \begin{cases} C_2/t & i\in A,\\ C_3/(1+|a_i|)&i\in B.\end{cases} \tag{7}
$$
Take $c$ less than half the minimum of $\Im m_*$ on the closed strip using upper boundary values at $\eta=0$, and $C_1$ greater than twice the maximum modulus plus one. Take $c_2$ small and $C_3$ large compared with the elementary diagonal bounds for $|a_i-z\Pi_{ii}|$ in $B$, then $C_2$ large as specified below. At height 10 the inequalities hold with slack by inversion of the diagonal plus a norm-small matrix. For the individual bounds one can use $G_{ii}=(1-(WG)_{ii})/(D_i-z\Pi_{ii})$ there. The trace on $A$ starts within $o(1)$ of the Riemann integral.

For completeness we derive the simultaneous error estimates needed under (7). Denote by $G^{(i)}$ the resolvent after deleting row and column $i$. The difference from the corresponding block of $G$ has rank at most one and trace norm at most
$$
 \|G e_i\|^2/|G_{ii}|\le C(\log^2 n+\eta^{-1})
$$
by (6) and (7). Summing (6) gives $\|G\|_{\rm HS}^2\le C n(\log n)^C/\eta$. The same Hilbert–Schmidt bound holds for $G^{(i)}$ by the difference estimate and $n\eta\ge n^\epsilon$.

Let $w$ denote row $i$ off the diagonal, and $v_{ij}=\mathbf E W_{ij}^2$. For every fixed small $\tau>0$, the inequalities
$$
 \left|wG^{(i)}w^{\mathsf T}-\sum_{j\ne i}v_{ij}G^{(i)}_{jj}\right|
 \le Cn^{-1+\tau}\|G^{(i)}\|_{\rm HS},\qquad
 |(w G^{(i)})_j|\le Cn^{-1/2+\tau}\|G^{(i)}e_j\|
$$
hold with overwhelming probability on a polynomial grid for all indices. Indeed condition only on the minor, apply Hanson–Wright [HW] to the real and imaginary parts and the subgaussian linear form bound, then take a union bound. These events use the actual minor norms on the right, so no independence conditional on (7) is being assumed. If a frozen minor is undefined outside the norm event, set the test matrix to zero there using its own invertibility test. Also $\max |W_{ii}|\le n^{-1/2+\tau}$ with overwhelming probability. Since $\max v_{ij}\le C/n$, the trace norm bound permits replacement of the minor diagonals by the full ones. The scalar Schur formula with $\tau=\epsilon/16$ gives under (7)
$$
 G_{ii}^{-1}=D_i-z\Pi_{ii}-\sum_{j\ne i}v_{ij}G_{jj}+O(n^{-\epsilon/4}). \tag{8}
$$

For $i\in A$ the variance sum in (8) is
$$
 Q+O(t|a_i-E|+t^2),\qquad
 Q=t m +\frac{t}{d}\sum_{j\in B}\phi(E-a_j)^2G_{jj}.
$$
Indeed the cutoff is flat within $A$, and on bounded frequency offsets the factor $t_b/(2b)$ has relative variation $O(1/n)$. The rational rounding changes each variance by $O(n^{-8})$ or less. Omitting a diagonal or one entry costs $O(1/n)$ in the sum, and reserving the Gaussian variance costs $O(u/t)$. All these errors are $o(t^2)$ under (7). On $B$ the cutoff is Lipschitz and only $O(n)$ indices in a fixed bounded range occur, with $|G_{jj}|\le C_3$. Thus $|Q|\le Ct$ with the constant independent of $C_2$, and $\Im Q\ge ct$. In particular
$$
 |a_i-z-Q|\ge c'(|a_i-E|+\eta+t),\qquad
 G_{ii}=\frac{1+O(t)}{a_i-z-Q}\quad(i\in A). \tag{9}
$$
This uses $D_i-a_i=O(t^2)$. Choose $C_2>4/c'$. All thresholds for large $n$ may depend on the fixed constants. Equation (9) improves the individual $A$ bounds, with a lower bound by an absolute positive constant for large $n$.

The absolute sum of the leading fractions in (9) divided by $d$ is $O(\log(1/t))$. Thus
$$
 m=m_*(z+Q)+O\big(t\log(1/t)+1/(nt^2)\big).
$$
Here the change of variable $i=(r+x)^2$ has normalized density $1+x/r$ and the integrand has derivative $O(t^{-2})$. End effects, including the even-size convention, are covered by the displayed error. The upper-half-plane branch of $m_*$ has bounded derivative up to the real axis away from $\pm1$ in this central region. Replacing $z+Q$ by $z$ costs $O(t)$, improving the first two bounds in (7). Finally the variance sum for any $i\in B$ is $O(t\log(1/t))$ using the improved absolute sum on $A$, the bound on $B$ and finite range. The $B$ denominators in (8) then have modulus between constant multiples of $1+|a_i|$, improving the remaining bounds.

Take a grid of mesh at most $n^{-10}$ in both variables including the extreme heights. The resolvent norm estimate gives a Lipschitz bound $O(n^2)$, so the improved inequalities propagate (7) to each next height and the estimates extend to the strip. For $j\ne i$, use (6) **on the minor** with $G^{(i)}_{jj}=G_{jj}-G_{ij}^2/G_{ii}$. Hence
$$
 \|G^{(i)}e_j\|\le (\log n)^C(1+|G_{ij}|)/\sqrt{\eta}.
$$
The linear form estimate and $G_{ij}=-G_{ii}(wG^{(i)})_j$ bound $|G_{ij}|$ on the grid by
$(\log n)^C n^{\tau}(n\eta)^{-1/2}(1+|G_{ij}|)$. The coefficient tends to zero, so this absorbs the unknown entry on the right. This proves (5).

## 4. Fixed energy in a finite buffer

The local coordinates of the eigenvalues of the compression of $P+W$ are $d(\lambda-r)$. We first give the proof for Gaussian entries in $AA$ and the original letters elsewhere. We claim convergence of the expected ordered distinct-index sums for every fixed number $k$ and compactly supported continuous test of these coordinates to the bulk GOE factorial measure of order $k$, with bounded moments of every order of the number in each fixed compact interval.

Realize the central Gaussian matrix as $W^0_{AA}+\sqrt u\,V$, where the residual has the reduced variances of Section 2 and the independent standard GOE $V$ has off-diagonal variance $1/n$ and diagonal variance $2/n$. Condition on everything but $V$. The frozen matrix
$$
 F=D_A+W^0_{AA}-W_{AB}(D_B+W_{BB})^{-1}W_{BA}
$$
has bounded norm on the good event. By (5) with $\Pi$ projecting onto $A$,
$$
 m_F(z):=n^{-1}\operatorname{Tr}(F-z)^{-1}
 = (d/n)\big(m_*(z)+O(t\log(1/t))\big).
$$
In particular it meets Definition 2.1 of [LSY] with $g_0=n^{-1/2}$, $G_0=n^{-1/10}$, and $g_0 n^{1/20}\le u\le n^{-1/20}G_0^2$. Orthogonal diagonalization of $F$ preserves the conditional GOE law. In the free-convolution normalization of [LSY] at zero,
$$
 \rho_{fc,u}(0)=1/2+o(1),\qquad n\rho_{fc,u}(0)/d\longrightarrow 1.
$$
To see this, on a fixed small closed complex disk centered at $i\pi/2$, $w\mapsto m_F(i y+uw)$ converges uniformly to $i\pi/2$ for $0<y\le u$ by the preceding estimate, since the input height is comparable with $u$ and $d/n\to1/2$. The map sends the disk into itself. Its fixed point there is the unique upper-half-plane solution of the free-convolution equation. Let $y\downarrow0$ in the density formula of [LSY, (2.5)–(2.6)].

Apply [LSY, Theorem 2.2] at energy zero, followed by GOE bulk convergence [DG] for even $n$. This gives the claim for $F+\sqrt u V$ on the scale $n\rho_{fc,u}(0)$, conditionally with uniform errors on the good event. Indeed a symmetric marginal normalized to probability must be multiplied by $(n)_k=n(n-1)\cdots(n-k+1)$ for ordered factorial sums, so the remaining prefactor relative to [LSY, (2.9)] is $(n)_k/n^k\to1$. The limiting matrix kernel of [DG, (1.27)] gives $R$ in (3) by taking the two-point correlation. The smooth compact tests of [LSY] suffice because majorizing indicators of fixed boxes in every order bounds all local count moments via ordinary powers expanded in falling factorials. Uniform approximation then permits continuous compact tests and the uniform $1+o(1)$ change to the scale $d$. On the bad conditioning event use the polynomial dimension bound against the superpolynomially small probability. The frozen matrix may be defined arbitrarily there.

It remains to unfreeze the complement. Put $D'=D_B+W_{BB}$ and $M=F+\sqrt u V$. For real $|x|\le 1/4$ the Schur complement of $D'-x$ in the shifted full matrix is
$$
 M-x\left[I+W_{AB}(D'-x)^{-1}(D')^{-1}W_{BA}\right]. \tag{10}
$$
The bracket is between $I$ and $(1+Ct)I$, since the spectrum of $D'$ avoids the intervening segment. The derivative of the entire Schur complement is $-I-W_{AB}(D'-x)^{-2}W_{BA}\le -I$. Thus each ordered eigenvalue crosses zero at most once and roots are counted with their nullities. For an eigenvalue $y$ of $M$ near zero, the corresponding root lies between $y$ and $y/(1+Ct)$, in either order. Conversely every root there has such a $y$ by min-max, including $y=0$. Hence on compact scaled sets the displacement is $O(t)$, using a slightly larger compact set for both spectra. Uniform continuity and the count bounds transfer the claim to the full finite buffer. This argument avoids requiring a perturbation of operator norm $o(1/d)$ when unfreezing.

## 5. Removing all Gaussian inputs

We detail the comparison since a fixed-energy statement after averaging over a perturbation of the final system would be insufficient. For fixed $k$ consider products of up to $k$ linear statistics
$$
 Y(f)=\operatorname{Tr} f(d(D+W)),\qquad f\in C_c^\infty(\mathbb R).
$$
Set $\epsilon=10^{-5}/(k+5)^2$, $\alpha=(2k+6)\epsilon$, $h=n^{-1+\epsilon}$, $\eta'=n^{-1-\alpha}$. Replace each factor by
$$
 Y'(f)=\frac{1}{d\pi}\int f(v)\,\Im\operatorname{Tr}G(v/d+i\eta')\,dv, \tag{11}
$$
where $\Pi=I$. We compare smoothings along the entire chain, paying the smoothing error only at its two ends.

By (5) at height $h$, every interval of width $h$ in $[-1/8,1/8]$ has at most $C n^{2\epsilon}$ eigenvalues, with overwhelming probability. In fact $h\Im\operatorname{Tr}G$ at its midpoint bounds the count up to a factor, and $|I_\ell|\max |G_{ii}|\le C n(\log n)^C$. For each level within $2h$ of zero, convolving $f$ with a Poisson kernel of scaled width $d\eta'$ costs $O(n^{-\alpha}\log n)$ by the Lipschitz bound and tail integration. In the bins at distance $jh$, $j\ge 2$, each outside contribution is $O(n^{-\alpha-2\epsilon}/j^2)$. Outside a fixed central interval even the dimension bound suffices. Consequently
$$
 |Y-Y'|\le C n^{2\epsilon-\alpha}\log n,\qquad |Y|+|Y'|\le Cn^{2\epsilon}.
$$
Products therefore change by $o(1)$ in expectation. The complement of the good event is harmless by the polynomial dimension bound, also for $Y'$ since the Poisson kernel has integral one.

Replace the $O(n^2)$ independent entries in $AA$ one at a time. Use a base matrix in which this entry is set to zero and write $y$ for its actual value multiplying a diagonal unit or a symmetric off-diagonal pair. On the base event of (5),
$$
 |G_{ij}(E+i\eta')-G_{ij}(E+ih)|
 \le \frac h{\eta'}\sqrt{\Im G_{ii}(E+ih)\Im G_{jj}(E+ih)} .
$$
This follows by the spectral representation and Cauchy–Schwarz, using $|x-E-ih|\le(h/\eta')|x-E-i\eta'|$. All entries at the smaller height are thus at most $C n^{\alpha+2\epsilon}$. The rank-at-most-two resolvent identity preserves this bound up to a constant for $|y|\le n^{-1/2+\epsilon}$ because the inverse on the affected coordinates is a convergent geometric series since $|y|n^{\alpha+2\epsilon}=o(1)$.

For $1\le p\le5$,
$$
 \left|\partial_y^p Y'(f)\right|\le C_p n^{\alpha+p(\alpha+2\epsilon)}. \tag{12}
$$
Indeed differentiate the resolvent and cycle the trace. Each term contains $p-1$ entries of $G$ and one entry of $G^2$. The latter is bounded by the geometric mean of the two imaginary diagonal entries divided by $\eta'$ by the ordinary Ward identity. The integral over a bounded interval has prefactor $O(1/n)$. Also $|Y'(f)|\le Cn^{2\epsilon}$ along this short interval by the base estimate and (12) for $p=1$.

Taylor expansion of a product through degree four at $y=0$ gives matching conditional polynomial expectations by the four moments. The remainder per entry is at most
$$
 C n^{-5/2+5\epsilon+2k\epsilon+5\alpha+5(\alpha+2\epsilon)}
 =o(n^{-2}).
$$
Here the five derivatives can hit at most five factors. The base event is independent of the replaced variable. The Gaussian tail beyond the stated interval costs less than every inverse power, even for the Taylor polynomials, and on a bad base one bounds the original two products by dimension powers. This proves the comparison.

Ordinary product moments give distinct-index tests by partitioning the indices according to equality and using products of the test functions on each repeated block. Smooth majorants give all local count moment bounds. Finite linear combinations of smooth tensor products approximate any compact continuous test uniformly with common compact support, proving the claim of Section 4 for the letters. Finally $\|\pi J|_{I_\ell}\|=O(\ell^{-12})$ for the compression. Its displacement on the $d$ scale tends uniformly to zero. The claim now holds for the actual finite section of (2).

## 6. Uniformity over long runs of cells

Fix $\psi(v)=(1-|v|)_+$, with integral one. Start with nonnegative compactly supported piecewise linear $g$ with rational breakpoints and rational values. Let $\lambda_i$ run over eigenvalues of the **finite** compression $H_{I_\ell}$ in this section. They are positive for large $\ell$ even for arbitrary words, since the maximum absolute row sum of the perturbation is $O(\sqrt{\ell})$ there. Define
$$
 w_\ell=2\ell+1,\qquad
 Z_\ell(g)=\frac{1}{w_\ell}\int_{\ell^2}^{(\ell+1)^2}
 \sum_{i\ne j}\psi(\lambda_i^2-x)\,g(\lambda_i^2-\lambda_j^2)\,dx .
$$
Uniformly for $r=\sqrt x\in[\ell,\ell+1]$, on bounded microscopic sets
$\lambda^2-x=d(\lambda-r)+O(d^{-2})$ and bounded squared offsets force bounded microscopic offsets. Sections 4–5 apply to the integrand with compact two-variable test $\psi(v)g(v-w)$. In particular, putting $I(g)=\int g R$,
$$
 \mathbf E Z_\ell(g)\to I(g),\qquad
 \sup_{\ell\ \mathrm{large}}\mathbf E |Z_\ell(g)|^p<\infty\quad(p<\infty). \tag{13}
$$
The first identity uses translation invariance and $\int\psi=1$. The second follows by Jensen for $p\ge1$ and the local count bound of order $2\lceil p\rceil$.

Write $R_0=2^m$ and consider $\ell\in[R_0,2R_0)$, $m$ a large integer. For a rational $0<\gamma<1$ set
$$
 B_m(g,\gamma)=
 \max_U\left|\frac{\sum_{\ell\in U}w_\ell(Z_\ell-\mathbf E Z_\ell)}
 {\sum_{\ell\in U}w_\ell}\right|
 +R_0^{-\gamma}\max_{\ell}Z_\ell,
$$
where $U$ ranges over consecutive runs in this dyadic block of length at least $R_0^\gamma$. Then
$$
 \mathbf E B_m(g,\gamma)\le C_{g,\gamma} R_0^{-\gamma/4} \quad\text{for large }m. \tag{14}
$$
Indeed split the indices into $b=O((1+m)^2)$ residue classes with spacing greater than twice the maximum buffer radius plus three. Within each class all the sets of letters are disjoint. For fixed even $p$ the $L^p$ norm of a sum of $a$ independent centered terms of bounded $p$-th moment is $O_p(\sqrt a)$, by expanding and excluding singleton indices. Apply this with weights divided by $R_0$, and sum the norms over classes by the triangle inequality and Cauchy–Schwarz. The norm of a centered average on a run of length $l$ is at most $C_{p,g}\sqrt{b/l}$. Taking the maximum costs a factor at most $R_0^{2/p}$ for the first term and $R_0^{1/p}$ for the second. Taking $p>16/\gamma$ proves (14).

Summability in $m$ now gives $B_m(g,\gamma)\to0$ simultaneously for all the countably many tests and exponents, almost surely. We will only use this deterministic property and the eventual bounds of (4) in the passage to (3).

## 7. A finite-choice deterministic version

This optional step gives a specification of one array without an unspecified draw from a probability-one set. It uses finite averages of finite-buffer observables. It never needs $R(v)$, any limiting constant, or the ordering of a target spectrum. It is expensive and can depend on the input $p_i$.

Enumerate the countable tests and exponents of Section 6 as $(g_j,\gamma_j)$, fixing any enumeration. For $m\ge m_0$ define the nonnegative cost
$$
 Y_m=\sum_{j=1}^m 2^{-j}\frac{B_m(g_j,\gamma_j)}
 {2^{-m}+\mathbf E B_m(g_j,\gamma_j)}
 +2^m\mathbf1_{\mathcal D_m}.
$$
Here $\mathcal D_m$ is failure of any norm bound in (4) with smaller shell index in $[2^m,2^{m+1})$. By the union bound in (4), $\sup_m\mathbf E Y_m<\infty$. One may replace the indicator by a continuous ramp from zero at the stated norm threshold to one at twice that threshold (take the maximum over blocks). This keeps the expectation estimate and suffices for compactness.

Group letters by the dyadic range of the smaller $s_i$. For large enough fixed $m_0$, $Y_m$ depends on groups $m-1,m,m+1$ only, since $B_\ell=o(\ell)$. Start with the lowest group. At stage $k$ choose a word for that whole finite group minimizing, to within one, the sum of the conditional expectations of $Y_m$ for $m\in\{k-1,k,k+1\}$ with $m\ge m_0$. Keep earlier groups fixed and integrate later groups with the original letter weights. A fixed ordering resolves ties. For example choose the first minimizer of values approximated to absolute error $1/4$. The ramp version allows such approximations given sufficient precision on the finite input data. Alternatively use exact minima as a mathematical specification. No efficiency or effective rate for the spectral limit is claimed.

For any $M\ge m_0$, run through group $M+1$ tracking the conditional expectation of $\sum_{m=m_0}^{M+2}Y_m$. At each step all terms that can change are included, so the conditional expectation increases by at most one, by averaging over the current group. At the end $Y_M$ is fixed. Nonnegativity gives $Y_M=O(1+M)$ for the same infinite word for all $M$. Thus the eventual block norm bounds hold, up to a constant. For every fixed $j$,
$$
 B_m(g_j,\gamma_j)\le C(1+m)2^j
 \left(2^{-m}+\mathbf E B_m(g_j,\gamma_j)\right)\longrightarrow0
$$
by (14). The proof uses the quantitative estimate on **fluctuations about finite means**, requiring no rate at all in (13). In the random version even the dependence of the word choice on the base spectrum is absent. For each fixed base almost every word works, and one may intersect these events for any countable list of bases.

## 8. Infinite operator and sharp windows

Fix any word with these properties. Write $\widetilde Z_\ell$ for the statistic of Section 6 on the positive spectrum of the infinite operator. We first prove for each of the countable tests
$$
 |\widetilde Z_\ell-Z_\ell|=O_{M,g,H}(\ell^{-M})\quad\text{for every } M. \tag{15}
$$
The finite transfer range in $s_i$ is essential. For any unit eigenvector of the full or compressed matrix with frequency in $[\ell-2,\ell+3]$, let $b(y)$ be its norm on $|s_i-\ell|\ge y$. For $B_\ell/3\le y\le B_\ell$ the eigenvalue equation gives
$$
 b(y)\le (C_H/B_\ell)\,b(y-4).
$$
Indeed (1) bounds the diagonal inverse there by $C/B_\ell$ and $K$ only connects distances at most four. Iteration gives $b(B_\ell-5)=O_M(\ell^{-M})$ for every $M$. Restriction to the finite buffer, or extension of a finite vector by zero, consequently has residual with this same superpolynomial bound. The restricted vectors change their Gram matrix entries by superpolynomially little.

For precision on multiplicities, in either direction take any subset of an orthonormal list of eigenvectors with frequencies in $[\ell-1,\ell+2]$. Its size is $O_H(\ell^2)$ by min-max or the buffer dimension. In the target system project the transferred vectors to the union of intervals of radius $\ell^{-D}$ around their original frequencies, for any fixed $D>0$. Outside this union the spectral theorem bounds each norm loss by $\ell^D$ times its residual. The projected Gram matrix is still invertible by the polynomial size bound. Therefore there are at least as many target eigenvalues in the union, with multiplicity, as source indices. Hall's finite matching theorem gives an injection matching all source indices within $\ell^{-D}$, separately in either direction. It is immaterial that the two injections can differ.

In the integral for a cell all contributing frequencies lie in this inner interval for large $\ell$. Apply the injection to each ordered pair and use nonnegativity of the other pairs. The two arguments of the test change by $O(\ell^{1-D})$. The polynomial pair bound and Lipschitz continuity permit $D$ arbitrarily large. The reverse injection gives the opposite inequality, establishing (15).

For the anchor integral over $[T,T+L)$, divide by $L$ and split into cells. A dyadic block meeting the interval has size comparable with $\sqrt T$ and there are boundedly many such blocks. Use a rational $0<\gamma<\delta$. Within each block the complete cells form one run. On runs of length at least $R_0^\gamma$, (13)–(15) give the limiting weighted mean $I(g)$ uniformly. Shorter runs contribute at most
$O(R_0^{1+2\gamma})/L=o(1)$ by the maximum term in $B_m$ and nonnegativity. Their total relative length also tends to zero. Partial end cells cost at most their full integrals divided by $L$, hence $o(1)$. This proves the anchor-integral limit for the infinite system.

Finally, put $\operatorname{supp}g\subset[-a,a]$. The difference between the integral anchored by $\psi$ and the sharp pair sum is bounded in absolute value by the sum of $g$ over pairs with first squared frequency within $a+1$ of an endpoint. Such a sum is bounded by the anchor integrals over the two endpoint strips enlarged by one more unit, using $\int\psi=1$. These lie in a bounded number of cells and again contribute $o(L)$. This proves (3) for the countable tests. On any compact support take a countable-test majorant equal to at least one there. Its limit controls the normalized pair mass, allowing uniform approximation of positive and negative parts by the countable tests. This proves the simultaneous assertion for every $g$ and all stated real windows.

## 9. One array for all surfaces and every nonzero coupling

**Uniform strengthening.** Choose any fixed countable list of families of ordered base frequencies. For a family indexed by a compact box $Q\subset\mathbb R^b$ assume
$$
 |p_i(y)-p_i(y')|\le C(1+s_i)|y-y'|,\quad y,y'\in Q,
 \qquad \text{and (1) at each }y. \tag{16}
$$
The constant in (1) may depend on $y$. A single typical array, or a single deterministically selected array, works in (3) simultaneously for every member of these families and every real $\theta\ne0$ with
$$
 H_\theta=P+\theta(W+\pi J).
$$
Here the array and amplitudes in the ordered bases are the same. In particular the list can cover **every closed connected orientable hyperbolic surface of curvature $-1$**. It is unnecessary to match eigenfunctions across two surfaces, even at a crossing. The uniformity of the limit in the window variables is as in (3) for each system.

First restrict $\theta$ to $1/q\le|\theta|\le q$ for a positive integer $q$. All estimates through (13) are uniform here if the constant in (1) on the buffer is bounded by a fixed number. In (5)–(9) the leading self-energy $Q$ acquires a factor $\theta^2$, so the imaginary lower bound remains a positive multiple of $t$. One still subtracts the same variance for the short GOE step from the **scaled** variances. The four matched moments scale together, and (10) still has an $O_q(t)$ bracket error. Uniformity of convergence in (13) follows from the uniform bounds and [LSY] with the same regularity constants, or by taking any sequence of input matrices obeying the bounds. No assumption on $p_i$ away from the buffer is used in that argument.

Here are details ensuring the uncountable quantifier. At scale $R_0=2^m$ use a mesh at most $R_0^{-7}$ on each of a fixed box and the two compact coupling intervals. For a fixed integer $h_0$ retain mesh points satisfying
$$
 |p_i(y)-s_i|\le h_0/\log(3+s_i)
 \quad(R_0/2\le s_i\le 3R_0).
$$
Exact retention is convenient. One can equally retain all points meeting this condition and any subset of those meeting the relaxed condition with $h_0+1$. For this box, $q,h_0,g,\gamma$, use as discrepancy the maximum of $B_m(g,\gamma)$ over the retained grid, zero if empty. There are at most $C R_0^{7(b+1)}$ grid points. In (14) this costs a further $O(R_0^{7(b+1)/p})$ in the moment argument. Taking even $p>16(7(b+1)+2)/\gamma$ still proves (14) for this maximum, with constants depending on the fixed data. The bound uses no independence across parameter points. Enumerate all these discrepancies in Section 7 in place of the original tests. Size-zero boxes, or just a singleton parameter, also cover any prescribed countable list of individual bases. Each discrepancy still depends on the same three groups of letters. Thus the same argument works both almost surely and for the finite-choice rule.

For a given parameter choose $q,h_0$ with slack. By (16) each nearest mesh point is eventually retained. For any word, the change of the buffer matrix in the ordered basis is $O(R_0^{-6})$ by (16) and the crude row sum $O(\sqrt{R_0})$. All its frequencies are of order $R_0$. The ordered squared levels change by $O(R_0^{-5})$ by min-max. Thus the difference of each $Z_\ell$ and of each mean is at most
$$
 C_{g,Q,q}R_0^{-5}\,(R_0\log^2 R_0)^2=o(1)
$$
using Lipschitz continuity and even counting all pairs. The centered averages and the normalized maximum inherit this error. The required discrepancies vanish. Section 8 now applies pointwise to every parameter for this **same** word.

Finally in each genus at least two the marked hyperbolic metrics modulo diffeomorphisms isotopic to the identity admit smooth local slices of real dimension $6\,\mathrm{genus}-6$ [DW]. Take countably many compact coordinate boxes inside the slices covering the space. Two nearby metrics in one box, their volume forms and inverse forms are comparable with relative error $O(|y-y'|)$ by smooth dependence and compactness. The Rayleigh quotient and min-max give the same relative bounds on all positive Laplace eigenvalues, including through multiplicities. Comparison on the whole box to a reference metric gives $p_i=O(1+s_i)$ uniformly, and thus (16) after taking square roots. Area is fixed within the genus by Gauss–Bonnet. Apply [B] pointwise. Any real orthonormal eigenbasis with the same ordering gives the same numerical matrices and the symmetry proof of Section 1 is unchanged under nonzero scaling.

## 10. Same propagation modulo compacts, different pair statistics

On each surface the same array works down to arbitrarily small **fixed** nonzero coupling. There is no uniformity at $\theta=0$. For these words, finite shell bandwidth and (4) also imply
$$
 \|(e^{ivH_\theta}-e^{ivP})\mathbf1_{P\ge r}\|
 \le C_{\theta,H}|v|(\log r)^{-1/4}
$$
for large $r$, by Duhamel since the initial spectral projection commutes with the free group. All iterated commutators of $K$ with $P$ on the finite span extend to compact operators. To see this, on neighboring shell blocks subtract the same scalar shell index from the two copies of $P$ in the commutator. The remaining two diagonal norms are uniformly bounded on these blocks, so each fixed number of iterations preserves the vanishing block norm and finite range.

Formula (3) suppresses a macroscopic coincidence term even when the base had degeneracies. Indeed test by a nonnegative tent of height one at zero and let its support shrink **after** the high-energy limit. The ordered distinct-index coincidence count is $o(L)$. The spectral mixing condition bypasses rather than rules out arithmetic length multiplicities of the underlying metric.

**A test distinguishing the two generators on the same surface.** In the basis used for (2), take $H_{\rm c}=\operatorname{diag}(s_i)+\pi J$. By (1) the diagonal difference from $P$ tends to zero and $J$ is compact. The Duhamel argument of §1 applies to both $H_{\rm c}$ and $H$. Thus their fixed-time conjugations agree modulo compacts. The common symmetry test of §1 also applies to $P,H_{\rm c}$, since the $s_i$ are algebraic and the leading Jacobi term is unchanged.

Truncate $J$ to its first $\lfloor i/2\rfloor$ rows and columns, dropping the bridge. The omitted tridiagonal part has norm $O(i^{-6})$ by the row sums. The retained finite block of $H_{\rm c}$ lies below $s_i$ for large $i$, since its top is at most $\sqrt{\lfloor i/2\rfloor}+\pi\|J\|$. The tail is diagonal. By min-max, the $i$th eigenvalue in the original numbering is $s_i+O(i^{-6})$. Its square is $i+O(i^{-11/2})$.

Use $g(v)=(1-16|v-1/2|)_+$ in (3). Its support $[7/16,9/16]$ stays away from every integer. Once both squared levels of $H_{\rm c}$ are high enough, their difference lies within $1/4$ of an integer. Every summand then vanishes, uniformly in the window width.

For $H$ from Theorem 1 the integral in (3) is strictly positive. On the support, $0<S(v)<16/21$ and $S'(v)<0$ because $\sin x-x\cos x$ has derivative $x\sin x>0$ for $0<x<\pi$. To check the sign of the remaining factor put $b=9/16$. The alternating Taylor bound through degree five for $\sin x$, valid here since $0\le x\le\pi b<2$, gives
$$
 \int_0^v S(w)\,dw\le b-\frac{\pi^2 b^3}{18}+\frac{\pi^4 b^5}{600}
 < b-\frac{b^3}{2}+\frac{b^5}{6}<\frac12.
$$
Here $3<\pi$ and $\pi^2<10$. Thus $R(v)>1-(16/21)^2>0$ on the support, and $g$ has integral $1/16$. The two pair limits differ even though the fixed-time propagation agrees modulo compacts.

The proof therefore supplies microscopic statistics under a specific energy-basis mixing condition. It leaves open a criterion in terms of the underlying classical dynamics or natural local Hamiltonians, the unperturbed surface case, other symmetry classes, and shorter windows outside the theorem.

## 11. A sharp stability scale independent of the band model

This section gives a transfer test for **arbitrary** bounded self-adjoint perturbations, including ones which do not preserve the energy basis. It also locates the gap between the construction and the bare problem.

**Proposition.** Let $A$ be bounded below with compact resolvent and $N_A(r)=r^2+O(r)$ at positive infinity. Let $D$ be bounded self-adjoint and
$$
 b(r)=\|D\mathbf1_{[r,\infty)}(A)\|=o(1/r).
$$
Then (3), using the full set of windows stated there, holds for $A$ if and only if it holds for $A+D$, in the same counting convention on the given Hilbert space. The scale cannot in general be weakened to $O(1/r)$, even if all eigenspaces are unchanged.

**Proof.** Count indices from the bottom including any low nonpositive levels for matching purposes. Write $a_i$ for the ordered levels of $A$, $b_i$ for those of $A+D$. At a large $a_i$, cut the perturbation to the block below $r=a_i/2$. All levels in this block remain below $a_i$, hence the $i$-th eigenvalue of the resulting operator equals $a_i$. The discarded perturbation has norm at most $2b(r)$ by splitting into the high columns and the high rows in the low columns. Therefore
$$
 |b_i-a_i|\le 2 b(a_i/2),\qquad |b_i^2-a_i^2|=o(1).
$$
In particular the second counting function also has the required coarse asymptotics.

Suppose either spectrum satisfies (3) and call it the reference. Corresponding unfolded points within bounded distance of a window or inside it differ by at most $\omega_T=o(1)$ uniformly, by the bound just proved. Let $\operatorname{supp}g\subset[-a,a]$ and majorize the indicator of $[-a-2,a+2]$ by a nonnegative compact continuous test. The pairs lying inside the window for both spectra and contributing to at least one sum have number $O(L)$ by (3) on the reference spectrum. Their test-value differences are bounded by the modulus of continuity at $2\omega_T$. All remaining contributing pairs have **both** reference points within $a+3$ of an endpoint. At each endpoint $x$ enclose this strip in a window starting at $x-a-4$ of length $(x-a-4)^{1/2+\delta/2}$. The majorant and (3) with $\delta/2$ bound these pair counts by $O(T^{1/2+\delta/2})=o(L)$. This proves both implications, including at the largest allowed width.

For sharpness take a generator satisfying (3) from Section 9. On its spectrum above 2 apply the strictly increasing map
$$
 f(\lambda)=\sqrt{\lfloor\lambda^2\rfloor+
                 (\lambda^2-\lfloor\lambda^2\rfloor)/8}.
$$
Keep all lower levels unchanged. The change of frequency is at most $1/\lambda$ at high frequency. No new degeneracy or eigenvector change is introduced, and the perturbation is compact. All high squared differences are now within $1/8$ of an integer. A nonnegative nonzero continuous test supported sufficiently close to $1/2$ gives zero eventually. But $R(1/2)>0$ since $S(1/2)=2/\pi$, $S'(1/2)<0$ and $\int_0^{1/2}S<1/2$. This proves failure at the big-O boundary.

For the successful arrays of Sections 8–9, in contrast,
$$
 \|K\mathbf1_{[r,\infty)}(P)\|\asymp(\log r)^{-1/4}.
$$
The upper bound is (4) and the shell band. For the lower bound choose a column with $s_i\in[r+1,r+2]$. There are order $r$ other indices within nominal distance one, excluding the two Jacobi neighbors. Each corresponding entry has modulus at least $c\sqrt{t_r/r}$ from the rounding rule and the smallest letter modulus. Apply $K$ to this column's unit vector. Thus the proposition gives **no** removal of this coupling. For example, the sufficient tail bound for this direct comparison with a variable strength would require $|\theta|=o((\log r)^{1/4}/r)$. In that regime the available variance in the central block is too small even for the reserved Gaussian step at $u=n^{-1/3}$. Its sharpness is for a universal norm-only guarantee, not a necessary decay rate for every individual pair of operators.

## 12. Sources and relation to other results

- [PC-1068](https://openrsi.foundation/openrsi-physics/commons/p/PC-001068/) and its [task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-001068/instruction.md). The formal objective is a fixed unperturbed surface. The counting and GOE conventions in (3) are the ones in that objective. The GOE sign convention can also be compared with [Gnutzmann and Seif, Eq. (41)](https://arxiv.org/abs/nlin/0309049).
- [B] Bérard's remainder as stated in [Bonthonneau, Theorem 1](https://arxiv.org/pdf/1603.05697#page=1).
- [Z] For the classical-limit convention see [Zelditch, Quantum ergodicity of C∗ dynamical systems, p. 14](https://arxiv.org/pdf/math-ph/0002008#page=14). We use the standard geodesic-flow fact about constant negative curvature as in the problem.
- [DW] [Daskalopoulos and Wentworth, §2.1.5, Proposition 2.10 and the slice description](https://math.umd.edu/~raw/papers/teich.pdf#page=13).
- [HW] [Rudelson and Vershynin, Theorem 1.1](https://arxiv.org/abs/1306.2872).
- [LSY] [Landon, Sosoe and Yau, Definition 2.1 and Theorem 2.2](https://arxiv.org/pdf/1609.09011#page=8). The fixed-energy universality input is theirs. The independent short GOE step is used solely for comparison.
- [DG] [Deift and Gioev, (1.23), Theorem 1.1 and Corollary 1.2](https://arxiv.org/pdf/math-ph/0411075#page=6). The even-dimensional bulk kernel and cluster functions give the factorial measures by the finite partition identities. For normalization, in the Hermite coordinate $x=\sqrt{n/2}\lambda$ the GOE weight is $e^{-x^2/2}$. The unitary Hermite kernel at the origin equals $\pi^{-1/2}\sum_{j<n/2}\binom{2j}{j}4^{-j}\sim\sqrt{2n}/\pi$. Thus (1.23) there gives intensity asymptotic to $n/\pi$ in the $\lambda$ coordinate, as in [LSY].
- [BEYY] [Bourgade, Erdős, Yau and Yin, §1, mean-field reduction](https://arxiv.org/abs/1602.02312). The use of Schur complements to compare band matrices with mean-field models has precedent. Our estimates concern a growing diagonal, fixed-width frequency transfers, a small coupling and one infinite array.
- [Bo Chen, Physics Commons submission 1957](https://github.com/OpenRSI-Foundation/physics-commons/issues/1957), [pinned summary](https://github.com/bochencs/pc1068-bgs-fixed-metric-mesoscopic-clt/tree/0d02bde442471e07419b292e79657949a1dd4946), describes smoothed mesoscopic statistics for fixed metrics. [Moy](https://arxiv.org/abs/2610.09869) studies smoothed mesoscopic statistics of randomly perturbed Schrödinger operators. [Chatterjee and Galkowski](https://arxiv.org/abs/1603.00597) construct small perturbations for quantum unique ergodicity, an eigenfunction property. The question here is microscopic pair statistics of one fixed nonlocal generator. We do not infer such statistics for their operators. No priority claim is made for the elementary freedom to change levels by a compact diagonal operator.

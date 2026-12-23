# A signed cell-mass criterion for the planar Weyl law and an exact excess from compensated wells

Let $V\in L^1(\mathbb R^2)$ be real, $W=-V$ and $c=\int W_+/(4\pi)$. Write $n(s)$ for the positive index of
$$
 b_s[u]=\int W |u|^2-s\int|\nabla u|^2,\qquad u\in C_c^\infty(\mathbb R^2).
$$
Thus $n(s)=N(-\Delta+s^{-1}V)$ in the variational convention of [PC-9711](https://openrsi.foundation/openrsi-physics/commons/p/PC-009711/). Indices may be infinite. Only strictly positive subspaces count. Real and complex versions agree by finite real symmetric form approximation, or one can use complex functions throughout.

**Answer.** Theorem 1 gives a necessary and sufficient condition for every real integrable potential using only signed masses on a prescribed sequence of square grids. Each finite step uses trigonometric constants, sums and products, with no spectral or variational input. The sizes grow and the condition is asymptotic. It is not a fixed-cost decision procedure or a characterization by one familiar norm. Theorem 2 gives a separate elementary sequence criterion on a family where throwing away the repulsive part can turn a finite Weyl coefficient into infinite index at every coupling.

## 1. The mass test

Take $N=2,4,8,\ldots$, $Q_N=(-N,N)^2$, $d=N^4$. Divide $Q_N$ into squares of side $h=N^{-2}$. Let $m_C=\int_C W$ and $x_C$ be their centres. Use the real column $e(x)$ of length $d$ with entries
$$
 e_{kl}(x)=\frac{2}{\pi\sqrt{k^2+l^2}}
 \sin\frac{\pi k(x_1+N)}{2N}\sin\frac{\pi l(x_2+N)}{2N},
 \qquad 1\le k,l\le N^2.
$$
Form
$$
 A=\sum_C m_C e(x_C)e(x_C)^T,\quad
 L=\frac8{\pi^2}\sum_{i=1}^{N^2}\frac1i,\quad B=L\sum_C |m_C|.
$$
For $s>0$ put $\delta=s/d$, $D_a=A^2+a^2I$, $b_a=B^2+a^2$. Choose the least nonnegative integer $k$ with $2^k\delta^2/b_\delta\ge 2\log d$. Starting with
$$
 Y_0=I/\sqrt{b_\delta},\quad R_0=I-D_s/b_s,\quad Z_0=I/b_s,
$$
iterate simultaneously $k$ times
$$
 Y_{i+1}=\tfrac12 Y_i(3I-D_\delta Y_i^2),\quad
 R_{i+1}=R_i^2,\quad Z_{i+1}=Z_i(I+R_i).
$$
Take the scalar
$$
 H_N(s)=\tfrac12\operatorname{tr}\{A^2 Z_k(I+A Y_k)\}.
$$

**Theorem 1.** The inner limit exists in $[0,\infty]$ at every fixed $s>0$. The required condition on $V$ is
$$
 \boxed{\displaystyle\lim_{s\downarrow0}s\lim_{N\to\infty} H_N(s)=\tfrac18\int W_+.} \tag{1}
$$
Equivalently the right side can be computed as $\lim_N\sum_C (m_C)_+/8$ by $L^1$ approximation by continuous compactly supported functions. The test survives arbitrary perturbations of the grid masses with $\sum_C|\Delta m_C|=o(1/\log N)$ using the corresponding perturbed $B$. No joint refinement rate in $s,N$ is assumed. It suffices to use $s=1/m$ for positive integers $m$, so only a countable array of scalar tests is needed.

### 1.1. Error at a single resolution

Put $f_s(x)=x_+^2/(s^2+x^2)$. Grouping indices by $\max(k,l)$ gives $\|e(x)\|^2\le L$. Hence $\|A\|\le B$. In the proof diagonalize this finite matrix. On each eigenvalue $x$, the scalar residual $r_i=1-(x^2+\delta^2)y_i^2$ is in $[0,1]$ and evolves by $r_{i+1}=r_i^2(3+r_i)/4$. The iterates $y_i$ stay positive. Thus $r_k\le\exp(-2^k\delta^2/b_\delta)\le d^{-2}$, and $x y_k$ differs from $x/\sqrt{x^2+\delta^2}$ by at most $d^{-2}$. Also $D_s Z_i=I-R_i$ and $\|R_k\|\le d^{-2}$ since $s^2/b_s\ge\delta^2/b_\delta$. Both factors $x^2 z_k$ and $(1+xy_k)/2$ are in $[0,1]$. Smoothing the sign costs at most
$$
 \frac{x^2}{2(s^2+x^2)}
 \left(1-\frac{|x|}{\sqrt{x^2+\delta^2}}\right)\le\frac{\delta^2}{4s^2}.
$$
It follows that $|H_N(s)-\operatorname{tr} f_s(A)|\le 2/d$.

Let $K_N=\int_{Q_N} W(x)e(x)e(x)^T dx$. Each entry of $e$ has gradient norm at most $1/N$. Thus $\|e(x)-e(x_C)\|\le\sqrt{2d}\,h/N$ in a cell. The trace norm of a rank-one product is the product of the vector norms. Subtracting the two outer products one factor at a time gives
$$
 \|K_N-A\|_1\le 2\sqrt{2Ld}\,h\|V\|_1/N=o(1).
$$
Perturbing the masses costs at most $L\sum|\Delta m_C|$ more in trace norm. For Hermitian matrices the trace of an increasing Lipschitz function changes by at most its Lipschitz constant times this norm. Indeed first add the positive part of the perturbation, then subtract its negative part. At either step all ordered eigenvalues move in one direction and the sum of absolute shifts equals the absolute trace shift. Apply this to $f_s$, which is increasing and $1/s$-Lipschitz.

### 1.2. Why the approximation sees the original test space

Let $n_N(t)$ count eigenvalues of $K_N$ strictly above $t>0$. The displayed sines are orthonormal for the Dirichlet energy. Thus $n_N(t)$ is the index restricted to their span. Each sine, extended by zero, is approximable uniformly and in energy by smooth compactly supported functions, by convolution. On any finite-dimensional strictly positive subspace positivity persists under sufficiently accurate joint approximation of a basis, since uniform approximation controls the potential term for $L^1$ weights. Therefore $n_N(t)\le n(t)$.

Conversely fix any finite family of smooth compactly supported tests. For large $N$ their supports are interior. The $L^2$-normalized sine coefficients of any such $u$ satisfy
$$
 |a_{kl}|\le C_p N^{-1}\left(\frac{N}{\max(k,l)}\right)^p
$$
by integration by parts $p$ times. Each normalized sine has sup norm $1/N$ and gradient norm in $L^2$ bounded by $C\max(k,l)/N$. Summing on shells beyond $N^2$ gives uniform error $O(N^{2-p})$ and even the sum of gradient norms of the terms is $O(N^{4-p})$ for $p>4$. Completeness of the ordinary sine series identifies the limit. This proves $n_N(t)\to n(t)$ at **every** $t>0$ by approximating a strictly positive subspace of any fixed finite dimension. No endpoint convention or closed realization is needed.

Write $f=f_1$. Layer integration and the estimates above give
$$
 H(s):=\lim_N H_N(s)=\int_0^\infty f'(u)n(su)\,du. \tag{2}
$$
Use domination by $f'(u)n(su)$ when integrable and Fatou when its integral is infinite. If $tn(t)\to c$ at zero then $n(t)$ is finite also at large $t$ by monotonicity. On $su<t_0$, $s n(su)\le C/u$ for small fixed $t_0$. The complementary integral after multiplication by $s$ is at most $s n(t_0)$. Since $\int_0^\infty f'(u)/u\,du=\pi/2$, this proves (1).

### 1.3. Reverse implication, including possible unbounded directions

Suppose $sH(s)\to c\pi/2$. Monotonicity and (2) imply finiteness of $n(t)$ for every $t>0$. Put $\lambda_j=\sup\{t>0:n(t)\ge j\}$ with empty supremum zero and infinity allowed. Strict positivity in each finite dimension persists on increasing $t$ slightly. Consequently $n(t)=\#\{j:\lambda_j>t\}$ and $H(s)=\sum_j f(\lambda_j/s)$ with $f(\infty)=1$.

On the compactified half-line $[0,\infty]$ use the finite measures
$$
 \eta_s=s\sum_{\lambda_j>0} f(\lambda_j/s)\,\delta_{\lambda_j/s}.
$$
Their masses are bounded as $s\downarrow0$. For all $a>0$ the continuous tests $g_a(x)=(1+x^2)/(a^2+x^2)$ yield
$$
 \int g_a\,d\eta_s=sH(as)\to c\pi/(2a)=
 \int_0^\infty g_a(x)\frac{c\,dx}{1+x^2}.
$$
Their linear span is uniformly dense. In the coordinate $y=1/(1+x^2)$ these are $(1+(a^2-1)y)^{-1}$. Finite differences around $a^2=1$ give all powers of $y$ in the uniform closure, and polynomials suffice. Thus the measures converge weakly to the displayed measure with no endpoint atoms. Apply this to the bounded test $\mathbf1_{(1,\infty]}/f$ extended as zero on $[0,1]$. Its only discontinuity has limiting mass zero, so
$$
 s n(s)\to c\int_1^\infty x^{-2}\,dx=c.
$$
Finally $H(s)$ is decreasing by (2) and monotonicity of $n$. Bracketing $s$ between $1/(m+1)$ and $1/m$ proves the sufficiency of the stated countable scales because $(m+1)/m$ tends to one. This proves Theorem 1. The scale dependence in (1) matters. A logarithmic average alone would lose information about sparse excess.

## 2. A geometric criterion for signed wells, including imperfect compensation

Use $j\ge1$, centres $z_j=(2^{-j},0)$, outer radii $R_j=2^{-j-4}$, inner radii $0<r_j<R_j$, $0<m_j\le 2^{-j}$ and $|\tau_j|\le1$. On the unit disk use the radial functions
$$
 \chi(y)=\mathbf1_{|y|<1}/\pi,\qquad
 \phi(y)=(4\mathbf1_{|y|<1/2}-\mathbf1_{|y|<1})/\pi.
$$
Define
$$
 W(x)=\sum_j \frac{m_j}{r_j^2}(\phi+\tau_j\chi)((x-z_j)/r_j),\qquad
 \ell_j=\frac{\log(R_j/r_j)}{2\pi},\qquad
 \gamma^2=\frac{\log 2-3/8}{2\pi}.
$$
The outer disks are disjoint and $W$ is integrable. Write
$$
 a_j=m_j\tau_j\ell_j,\qquad b_j=\gamma m_j\sqrt{\ell_j},\qquad
 p_j=\frac{a_j+\sqrt{a_j^2+4b_j^2}}2 .
$$

**Theorem 2.** Suppose $a_j\to0$ and $b_j\to0$. Then with $P(t)=\#\{j:p_j>t\}$,
$$
 \limsup_{s\downarrow0}s n(s)=c+\limsup_{t\downarrow0}tP(t),\qquad
 \liminf_{s\downarrow0}s n(s)=c+\liminf_{t\downarrow0}tP(t). \tag{3}
$$
This includes infinite limits. In particular the Weyl criterion is exactly $k p_k^*\to0$ for the decreasing rearrangement. If $j p_j\to L_0$ then the coefficient is $c+L_0$. Here $c=\sum_j m_j(3+\tau_j)/(16\pi)$.

### 2.1. The two modes of one well

Work in $Q=(-2,2)^2$ with either $H^1_0(Q)$ or $H^1(Q)$ with average trace zero on $\partial Q$, with gradient norm. The latter is a Hilbert space by Poincaré and the trace theorem. Write $M_j(\rho)$ for the circle average of $u$ at radius $\rho$ about $z_j$ and $D_j$ for the inner disk. There are orthonormal energy vectors $h_j,g_j$ supported in the outer disk with
$$
 M_j(r_j)-M_j(R_j)=\sqrt{\ell_j}\langle u,h_j\rangle,\qquad
 \int\phi(y)u(z_j+r_j y)\,dy=\gamma\langle u,g_j\rangle.
$$
Use inner products linear in the first slot. For $h_j$ take the function $\log(R_j/\rho)/(2\pi)$ truncated to zero outside and to $\ell_j$ inside, divided by $\sqrt{\ell_j}$. Radial integration proves the formula. For $g_j$ rescale to $D_j$ the radial solution $-\Delta G=\phi$ on the unit disk with zero boundary, extend by zero and divide by $\gamma$. Indeed
$$
 -2\pi t G'(t)=F(t)=
 \begin{cases}3t^2& t\le1/2,\\1-t^2&1/2<t\le1.\end{cases}
$$
There is no boundary flux. The squared norm is $\int_0^1 F(t)^2 dt/(2\pi t)=\gamma^2$. Energy is invariant under planar dilation. The gradients are disjoint between the two modes and across disks. All formulas extend by continuity.

Set $u_j(y)=u(z_j+r_j y)$, $v_j=u_j-M_j(r_j)$ and write $H_j=\langle u,h_j\rangle$, $G_j=\langle u,g_j\rangle$, $U_j=M_j(R_j)$. For smooth $u$ the contribution to the potential form is
$$
 m_j\tau_j|U_j+\sqrt{\ell_j}H_j|^2
 +2m_j\operatorname{Re}\big[\overline{(U_j+\sqrt{\ell_j}H_j)}
       (\gamma G_j+\tau_j\int\chi v_j)\big]
 +m_j\int(\phi+\tau_j\chi)|v_j|^2 . \tag{4}
$$
All integrals here are on the unit disk. The two-mode part is $a_j|H_j|^2+2 b_j\operatorname{Re}(\overline{H_j}G_j)$, with exactly one positive eigenvalue $p_j$.

### 2.2. Uniform control of the rest

The norm of $U_j$ is at most $C\sqrt{1+j}$. To see it compare its circle with one of fixed radius $1/2$ by the same logarithmic estimate. The latter average is uniformly bounded by the trace inequality on translated fixed disks inside $Q$. Also $|\int\chi v_j|\le C\|\nabla u\|_{L^2(D_j)}$ by Poincaré with zero boundary average. Each remaining term above involving $U_j$ or $\tau_j\sqrt{\ell_j}$ is a product of two functionals or its real part. The trace norms of their representing operators sum to at most
$$
 C\sum_j\big[m_j(1+j)+\sqrt{(1+j)m_j|\tau_j||a_j|}\big]<\infty,
$$
by the rank-one norm formula. The sum on $j>J$ tends to zero.

For the last integral in (4) the map $u\mapsto(v_j)_{j>J}$ is contractive into the direct sum of disk energy spaces with zero mean trace. The local quadratic form in absolute order is bounded above and below by $\pm C m_j\int |v_j|^2$. On the unit disk with that constraint the positive comparison operator has eigenvalues $\le C m_j/k$, $k\ge1$. Here is a direct justification. Extend to a fixed square by a bounded $H^1$ extension (radial reflection in a collar and a fixed cutoff suffice). Poincaré controls the full norm by energy. Imposing zero means on the $q^2$ equal squares gives squared $L^2$ norm at most $Cq^{-2}$ times energy by the square Poincaré inequality. Optimize $q$ below $\sqrt{k}$ and use the original inequality for the first few indices. This also proves compactness by finite-rank approximation. Summing comparison counts over the disks and pulling back by the contraction bounds each sign count by $C\sum_{j>J}m_j/t$.

Thus the signed form for $j>J$ extends from smooth tests as a compact direct sum of the two-mode matrices plus a compact self-adjoint error $E_J$ with
$$
 n_\pm(t;E_J)\le \epsilon_J/t,\qquad\epsilon_J\to0. \tag{5}
$$
Here $n_\pm$ count eigenvalues of $\pm E_J$ above $t$. Use half the threshold for each error type and intersect the corresponding low subspaces. This extension concerns the **signed form**. Absolute integrability against every energy function was never needed.

### 2.3. Recovering the coefficient

The bounded core $j\le J$ gives a compact operator on either energy space with count asymptotic $s n_{\rm core}(s)\to c_J=\int(W_{\le J})_+/(4\pi)$. Indeed, bracket by upper and lower step potentials on a uniform square mesh and use Neumann and Dirichlet squares. At fixed mesh the quadrant lattice count gives the stated factor on each positive square, with nonpositive squares contributing no strictly positive directions. The finite union of interfaces has area zero, so the sums converge. The upper bound can discard the outer trace constraint and the lower bound can use functions zero on the mesh boundaries.

The core annihilates both modes of each omitted disk since the functions vanish on its support. Therefore before adding $E_J$ the count is **exactly** the sum of the core count and $\#\{j>J:p_j>s\}$. This orthogonality is essential. Compactness of the two-mode tail uses $a_j,b_j\to0$. In the Dirichlet space the resulting index is a lower bound on the plane count by smooth approximation of finite strictly positive subspaces in the extended form. In the mean-trace space it is an upper bound up to one dimension. Indeed impose the single trace condition on plane tests and restrict them to $Q$. This removes only exterior kinetic energy and the restriction is injective on a strictly positive subspace. On smooth restrictions the extended potential form equals the integral by (4) and absolute convergence for smooth bounded functions.

With $0<\varepsilon<1$ compare at $(1+\varepsilon)s$ for the lower and $(1-\varepsilon)s$ for the upper bound, paying at most $\epsilon_J/(\varepsilon s)$ in each by (5). Apply upper limits to both inequalities, or lower limits to both. With $L$ the corresponding limit superior or inferior of $tP(t)$ we get bounds
$$
 \frac{c_J+L}{1+\varepsilon}-\frac{\epsilon_J}{\varepsilon}
 \quad\text{and}\quad
 \frac{c_J+L}{1-\varepsilon}+\frac{\epsilon_J}{\varepsilon}.
$$
Let $J\to\infty$, then $\varepsilon\downarrow0$. This proves (3). The rearrangement statement follows by testing just below each ordered value and at counts $P(t)$. If $jp_j$ converges, compare the tail to constant multiples of $1/j$.

### 2.4. Two changes of regime

Take $m_j=2^{-j}$ and $\ell_j=(j^{-q}/(\gamma m_j))^2$, $q>0$, fixing $r_j=R_j e^{-2\pi\ell_j}$. At $\tau_j=0$ we have $p_j=j^{-q}$. The excess is zero for $q>1$, exactly one at $q=1$ and infinite for $q<1$. In **all** these cases replacing $W$ by $W_+$ yields infinite index at every $s>0$. Indeed the disjoint $h_j$ give potential integrals $3m_j\ell_j/4\to\infty$ for $W_+$, and each finite span can be smoothed on its finitely many disks. A sufficient test on $W_+$ misses even the first regime.

At $q=1$ take $\tau_j=\beta/(j m_j\ell_j)$ for all sufficiently large $j$ (choose zero for any inadmissible early terms). The imbalance tends to zero. Here $a_j=\beta/j$, and the excess above the corresponding Weyl coefficient is $(\beta+\sqrt{\beta^2+4})/2$. Both signs of $\beta$ matter.

## Comparison

[Qian, issue 2976](https://github.com/OpenRSI-Foundation/physics-commons/issues/2976) already gives an equivalent determinant condition on the nonpositive class, with a nonradial attractive spike calculation. Equation (1) uses signed linear cell data and a different approximation and converse. Equation (3) measures the effect of charge balance within shrinking wells. The mixed term survives exact compensation and has square-root logarithmic scale. The weak tail and disjoint spike questions were motivated by that earlier work. See [review](review.md) for sources, limits and internal checks.


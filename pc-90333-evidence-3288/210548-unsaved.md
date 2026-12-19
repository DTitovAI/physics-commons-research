# A uniform log expansion for rare attenuation through $2n$ real Gaussian layers

Denis Titov · Independent researcher · [PC-90333](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90333)

## 1. Result

Let $P$ be the product of $2n$ independent $n$ by $n$ matrices of independent standard real normals. Set $p_n(L)=\Pr(\|P\|_{\rm op}^2\le e^{-L})$, with no variance rescaling. With natural logarithms put
$$
 N=2n,\quad a=(n+1)/4,\quad \alpha=na,\quad h=1+n/2,\quad
 T=L+N(\log2-\gamma)+\psi(h)-\psi(1/2),\qquad t=n/T,
$$
$$
 B_r=\prod_{j=0}^{r-1}\frac{j!}{(N-r+j)!},\quad
 S(l)=\prod_{j=1}^l\Gamma(j/2),\qquad
 K_n=\frac{2^{-N\alpha}\pi^{2\alpha}B_n S(n+1)}
 {S(n)^{N+1}\sqrt\pi\,\Gamma(h)^n}.
$$

**Theorem.** Uniformly for sufficiently large $n$ and $L\ge C_0 n$ with an absolute, sufficiently large $C_0$,
$$
 \log\frac{p_n(L)}{K_ne^{-\alpha L}T^{n^2}}
 =-\frac{\pi^2}{3}(n^2-1)t^2+O(n^2t^3)+O(e^{-cL}) . \tag{1}
$$
Here $c>0$ is absolute. Thus the limit in the question is **yes**, equal to $-\pi^2/3$ on the whole proposed window. In fact when $L/n\to\infty$ the remainder divided by $n^2t^2$ goes to zero, since $T=L+O(n)$, including when $L/n^2$ does not go to zero.

We start with the operator-ball contour and rectangular residue of Zhang and Cui [1]. Their logarithmic shift and degree-two coefficient are used unchanged. The main issue is to bound a signed many-variable residue relatively when its normalized value can be exponentially small. We prove a uniform zero-free estimate using a finite recurrence for orthogonal polynomials, absorb the two-trace interaction by centering, and compare different numbers of residue variables before estimating the remaining lines. The proof does not give a relative error tending to zero after retaining only the quadratic term in the exponent throughout the window.

## 2. Reduction and the functional to estimate

Here are the precise inputs from [1, §§2–3 and §6]. We give a normalization check in the appendix. Write $d_r=\binom r2$, $X=2^N e^L$, $H(v)=-v\tan(\pi v)$ and $U(v)=\tan(\pi v)/(\pi v)$, with removable values understood. The operator-ball contour is
$$
 p_n(L)=\frac{\pi^{n/2} S(n+1) X^{-\alpha}}
 {n! S(n)^{N+1}\sqrt\pi}
 \int_{(1/8)^n}\prod_i\left[
 X^{z_i}\Gamma(z_i)^N\frac{\Gamma(1/2-z_i)}{\Gamma(h-z_i)}
 \frac{dz_i}{2\pi i}\right]\prod_{i<j}H(z_i-z_j).
 \tag{2}
$$
Shift each upward line to $-1/4$. The real parts of differences stay within $3/8$ of zero, hence only individual poles at zero are crossed. Stirling decay justifies each fixed-size move. Write
$$
 W(z)=\Gamma(1+z)^N
 \frac{\Gamma(1/2-z)\Gamma(h)}{\Gamma(1/2)\Gamma(h-z)}
 e^{(\log X-T)z},\quad
 F_r(z)=\prod_i W(z_i)\prod_{i<j} U(z_i-z_j).
$$
Then $\log W$ has zero constant and linear terms and its coefficients of degree $j\ge2$ are bounded by $nC^j$. The log gamma coefficients at $s\ge1/2$ are bounded in modulus by $\sum_{l\ge0}(s+l)^{-j}/j$. The even function $\log U(v)$ starts with $(\pi^2/3)v^2$ and has geometrically bounded coefficients.

We scale residue variables by $z_i=t y_i$. Put $P_j(y)=\sum_{i=1}^r y_i^j$, including $P_0=r$. Define the normalized linear functional
$$
 {\cal E}_r f=\frac{(-1)^{d_r}}{r! B_r n^{r(N-r)}}\,
 {\rm Res}_{y=0}\ \Delta(y)^2 e^{nP_1(y)}
 \prod_i y_i^{-N}\ f(y),
 \qquad \Delta(y)=\prod_{i<j}(y_i-y_j).
 \tag{3}
$$
Residue here means simultaneous extraction of the coefficient of $\prod_i y_i^{-1}$. At $r=0$ take evaluation on constants. For $r\le N$, ${\cal E}_r1=1$ by the Hankel calculation below. The term with all lines replaced by residues, divided by $K_ne^{-\alpha L}T^{n^2}$, is
$$
 A_n(t)={\cal E}_n F_n(t y).
$$
Indeed each internal pair supplies $-\pi (z_i-z_j)^2 U(z_i-z_j)$, and rescaling contributes $t^{-r(N-r)}$. We will also need the analogous expression for $r=n-k$ with $k$ free lines. We first treat the single-trace functional in (3).

## 3. Uniform nonvanishing of finite Hankel determinants

**Lemma 1.** There are absolute $R>1,\eta>0,C<\infty$ such that for all $0\le r\le N$ and all polynomials $g(y)=\sum_{j=1}^{N-1}g_jy^j$ with $\|g\|=\sum_j R^j|g_j|<\eta$,
$$
 Z_r(g)={\cal E}_r \exp(n\textstyle\sum_i g(y_i))
$$
is nonzero. With the holomorphic logarithm vanishing at the origin,
$$
 f_r(g)=n^{-2}\log Z_r(g),\qquad
 |f_r(g)|\le C,\qquad |f_r(g)-f_l(g)|\le C|r-l|/n . \tag{4}
$$
Higher powers of a single variable may always be omitted from the exponent since they cannot contribute in (3). All norms and constants in the proof are independent of the growing number of coefficients.

### 3.1 Finite Toda equations

Use the complex bilinear moment form on $\mathbb C[y]/(y^N)$
$$
 \langle p,q\rangle_g={\rm Res}_0\, y^{-N} e^{ny+ng(y)}p(y)q(y).
$$
Let $D_r$ be the leading Hankel determinant of order $r$ in $1,y,\ldots$, with $D_0=1$. Determinant expansion gives $Z_r=D_r(g)/D_r(0)$. With $n$ replaced in $e^{ny}$ by $v$, the unperturbed determinant is
$$
 D_r(0;v)=(-1)^{d_r} B_r v^{r(N-r)}.
$$
In fact the $(i,j)$ moment is $v^{N-1-i-j}/(N-1-i-j)!$ for indices starting at zero, using zero for a negative factorial reciprocal. At $v=1$ multiply row $i$ by $(N-1-i)!$ and take the Vandermonde determinant of falling factorials at $N-1-i$. The stated power of $v$ is common to every determinant term.

Until a leading determinant vanishes, let $p_i$ be the monic orthogonal polynomials through index $N-1$ and $h_i=D_{i+1}/D_i$ their squared bilinear norms. Multiplication by $y$ has rows
$$
 y p_i=p_{i+1}+a_i p_i+b_i p_{i-1},\quad
 b_i=h_i/h_{i-1}\ (1\le i<N),\quad b_0=b_N=0 ,
$$
where $p_N=y^N=0$ in the quotient. Let $J$ be this tridiagonal matrix with superdiagonal one, so $J^N=0$. At $g=0$,
$$
 a_i=(N-1-2i)/n,\qquad b_i=-i(N-i)/n^2.
$$
The diagonal follows by differentiating $\log h_i$ in $v$ at $v=n$, or equivalently taking the logarithmic derivative without choosing a branch.

For coefficients $|c_j|\le1$, vary $g_s(y)=\sum_{j=1}^{N-1}c_j s^j y^j$, with $s$ complex. Write $V=\sum_j j c_j s^{j-1}J^j$. Dots denote differentiation in $s$. Then
$$
 \dot h_i/h_i=n V_{ii},\qquad
 \dot a_i=n(V_{i+1,i}-V_{i,i-1}),\qquad
 \dot b_i=n b_i(V_{ii}-V_{i-1,i-1}). \tag{5}
$$
Out-of-range entries in the diagonal evolution are zero. For the last equation only $1\le i<N$ is needed. Differentiating orthogonality gives $\dot p=-n V_-p$ for the column of polynomials and the strictly lower part $V_-$. Consequently $\dot J=n[J,V_-]$, giving the middle equation. The other two follow by differentiating the norms. The equations for $a,b$ are polynomial even away from the recurrence representation.

### 3.2 Smooth formal coefficients through order $n$

We show that (5) for $a,b$ has a uniformly bounded analytic solution on a fixed disk in $s$. The factor $n$ in the vector field requires care. Use a temporary doubly infinite tridiagonal array with diagonal $a(x)$ and lower entry $b(x)$ in row $x=i/n$, neighbor rows at $x\pm1/n$. Use (5) as formal equations at every row with initial values $2-1/n-2x$ and $-x(2-x)$. At both $x=0,2$ the lower entry stays zero due to its factor in (5). A path leaving the finite interval of rows and returning must use a zero lower edge. The same is true of paths computing the two missing lower entries in the diagonal equation. Thus restriction gives exactly the finite formal coefficients.

Write $a^{[k]},b^{[k]}$ for coefficients of $s^k$. They are polynomials in $x$ of degrees at most $k+1,k+2$. Indeed, in a path of length $j$ and displacement $d$ (final column minus initial row), the product coefficient of order $l$ has degree at most $l+j-d$. Horizontal steps have degree allowance one, lower steps two and upper steps zero, in addition to the coefficient orders. To calculate order $k\ge1$, the $j$th forcing in (5) uses order $k-j$ from the path products, including any outside factor $b$. In the diagonal equation the path displacement is $-1$ and taking a difference of neighboring translates reduces the degree by one. In the $b$ equation the paths are diagonal and one multiplies their difference by $b$. This proves the induction.

For a polynomial $p=\sum p_m x^m$ write $|p|_A=\sum|p_m| A^m$. For $0\le k\le n$ set $A_k=5-2k/n$ and
$$
 U_k=\max\big(|a^{[k]}|_{A_k},|b^{[k]}|_{A_k},[k=0]\big).
$$
This use of $U_k$ is separate from the analytic pair factor $U(v)$. A path of length $j$ shifts factors by at most $j/n$, and the outside one-step difference uses at most another $1/n$. Since every factor order $l$ is at most $k-j$, we have $A_l-A_k\ge 2j/n$. Translations are paid for by $|p(x+h)|_A\le |p|_{A+|h|}$. For the difference itself use
$$
 n|p(x\pm1/n)-p(x)|_A
 \le \frac{\deg p}{A+1/n}|p|_{A+1/n},
$$
by integrating the derivative. Here $p$ is the whole path product at a given coefficient, before taking the outside difference. Its degree is at most $k+1$. The cost is canceled up to an absolute factor by division by $k$ in the recurrence. Each path has at most $3^j$ choices. Hence with $U_*(z)=\sum_{l=0}^n U_l z^l$ and an absolute $C$,
$$
 U_k\le C\sum_{j=1}^{k} j\,3^j [z^{k-j}] U_*(z)^{j+1}.
$$
An extra factor with positive constant coefficient covers the equation without an outside $b$. The majorant with equality and fixed sufficiently large constant term $M$ is analytic at zero, by the implicit function theorem applied to $Y=M+C Y(3zY)/(1-3zY)^2$. Induction on coefficients gives $U_k\le C_1^{k+1}$ through $n$.

### 3.3 From truncated solutions to the actual flow

Truncate $a,b$ at order $n$ on the finite array. On a sufficiently small fixed disk $|s|\le s_0$ these polynomials and their derivatives are uniformly bounded by the geometric estimate. On a fixed larger box of arrays, using the max norm on entries, the vector field of (5) is bounded and Lipschitz with constants at most $C_2 n$ on this disk, shrinking $s_0$ if necessary. Indeed the matrix row-sum norm is bounded by a constant $B$, and a difference of $j$th powers costs at most $jB^{j-1}$ times the norm of the difference. Choose $s_0B<1/2$. The residual of the truncated differential equations vanishes to order $n$ and is bounded by $C_3n$ on the disk. It is at most $C_3 n(|s|/s_0)^n$ inside.

Along each radial segment of length $\sigma<s_0$ the actual solution differs from the polynomial by at most
$$
 C_3 n\sigma\,(\sigma/s_0)^n e^{C_2 n\sigma}
$$
as long as it stays in the larger box, by Gronwall. Choose $\sigma>0$ so small that this is less than the margin to the boundary for every $n$. This proves continuation by the first-exit argument. In particular along a segment up to a putative first Hankel zero, all Jacobi entries are bounded. The logarithmic derivatives $\dot D_r/D_r=n\sum_{i<r}V_{ii}$ are then bounded by $Cnr$, ruling out that zero by integration. Thus no leading determinant vanishes for $|s|\le\sigma$. This argument does not assume convergence of the infinite array solution.

Choose $R>1/\sigma$ and, for example, $\eta=1/2$. Every tilt in the stated ball has the form $g_\sigma$ above, with $c_j=g_j/\sigma^j$. Nonvanishing on the convex coefficient ball gives single-valued logarithms normalized at zero. Integrating the logarithmic derivatives along this interpolation, terms cancel between the first $\min(r,l)$ rows in the two determinants, giving (4). This proves Lemma 1.

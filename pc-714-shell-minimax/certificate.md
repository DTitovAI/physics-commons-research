# A convergent expansion and a uniform complex error bound

This is the analytic and arithmetic certificate for [the main proof](proof.md). All bounds are for $0\le t\le T=1/4$, $0<\nu\le V=10^{-6}$. Write $\rho=t/T$, $\mu=VT$. The program [verify.py](verify.py) performs only integer and rational calculations with outward rounding. See [verification.txt](verification.txt) for its output. None of the estimates use claims of nonuniqueness.

## 1. Norms and degree

Set the initial phases to zero. Allow complex amplitudes $r=(r_1,r_2,r_3)$ with $\sum |r_i|^2\le M$. Set $x_i=r_i^2$, so $\sum|x_i|\le M$. For a Fourier field $f$ put
$$
 A(f)=\sum_k|\widehat f(k)|_2,\qquad
 B(f)=\max_j\sum_k|\widehat f_j(k)|.
$$
Use Euclidean absolute norms also for complex vectors. Pairings extending real quadratic forms below are bilinear. Let $\mathcal N(f,g)=-\mathbb P[(g\cdot\nabla)f]$, with the derivative on the **first** field. For $f$ supported on $|k|_1\le i$,
$$
 A(\mathcal N(f,g))\le i A(f)B(g).
 \tag{1}
$$
Indeed at input wave vector $p$ the sum over $q$ of $|p\cdot\widehat g(q)|$ is at most $|p|_1 B(g)$. Orthogonal projection has norm at most one. The heat multiplier contracts both norms.

Let $U_1$ be the heat flow of the initial field, and recursively
$$
 U_n(t)=\int_0^t e^{\nu(t-s)\Delta}
   \sum_{i+j=n}\mathcal N(U_i,U_j)(s)\,ds,\qquad n\ge2,
$$
where degree indices are positive. These are finite Fourier sums homogeneous of degree $n$ in $r$, supported on $|k|_1\le n$. The mean mode vanishes since the advecting factor is divergence free. A monomial $r^\alpha$ at mode $k$ requires $\alpha_{i+1}\equiv k_i\bmod 2$ by counting the initial frequencies. In particular only odd $n$ contribute to $P_1$.

## 2. The first fourteen degrees

Use the comparison
$$
 W_n(t)=t^{n-1}(p_n+\nu t d_n),\qquad 1\le n\le K=14.
$$
Here $p_1$ is the initial field, $d_1=\Delta p_1=-p_1$, and
$$
 (n-1)p_n=\sum_{i+j=n}\mathcal N(p_i,p_j),\qquad
 n d_n=\Delta p_n+\sum_{i+j=n}[\mathcal N(p_i,d_j)+\mathcal N(d_i,p_j)]
 \quad(n\ge2).
$$
Thus the equation for $W_n$ has residual
$$
 -\nu^2\left(t^n\Delta d_n+t^{n+1}\sum_{i+j=n}\mathcal N(d_i,d_j)\right)
$$
after moving the heat and nonlinear terms to the left. This holds at $n=1$ too, with the empty sum. The initial value is exact in each degree.

The routines `start, coeff, levels` store the Fourier coefficients as $i$ (imaginary unit) times real rational vectors multiplying the indicated monomials. The sign in the projected convolution is positive since $-i\,i^2=i$. Each coefficient is indexed by $(k,\alpha)$ and the program projects by subtracting the component parallel to $k$ after integer accumulation. In $d_n$ the Laplacian contributes $-|k|^2p_n/n$. The projection and parity checks include the antisymmetry under $k\mapsto-k$ of the stored vectors.

Let $P_n,D_n$ be upper bounds for $T^{n-1} A(p_n),T^{n-1} A(d_n)$ over the amplitude domain. For $n\ge3$ sum the norm of each coefficient using
$$
 |r^\alpha|\le M^{n/2}\prod_j(\alpha_j/n)^{\alpha_j/2}
$$
by weighted arithmetic–geometric mean, with $0^0=1$. Roots are rounded upwards on a grid of step $10^{-19}$ by integer square roots. For the first degree use $P_1^{\rm bd}=D_1^{\rm bd}=\sqrt{3M}$ as an upper bound before rounding, where the superscript distinguishes this scalar from the projection. For the second use $P_2^{\rm bd}=MT$ and $D_2^{\rm bd}=2MT$. Indeed each component of $p_2$ is a product of two different initial waves with one differentiated, up to sign. Projection leaves this product unchanged since its output component is transverse. Hence $A(p_2)\le\sum_{i<j}|r_i r_j|\le M$, $B(p_2)\le M/2$, and $d_2=-2p_2$.

Put $A_n=P_n+\mu D_n$ rounded upwards, and $B_n=A_n$ except that $B_1=\sqrt M(1+\mu)$ rounded upwards and $B_2=A_2/2$. Then $\rho^{n-1}A_n,\rho^{n-1}B_n$ bound the two norms of $W_n$. Define $\epsilon_n$ successively as upper bounds for
$$
 \begin{aligned}
 &\frac{\mu^2}{n+1}
  \left(n^2D_n+T\sum_{i+j=n}iD_iD_j\right)\\
 &\hspace{12mm}+\frac{T}{\max(1,n-1)}
 \sum_{i+j=n}i\big[\epsilon_i B_j+(A_i+\epsilon_i)\epsilon_j\big].
 \end{aligned}                                                        \tag{2}
$$
Then $A(U_n-W_n)\le\rho^{n-1}\epsilon_n$. To check this, integrate the residual, using $|k|^2\le n^2$, bounding the denominator $n+2$ by $n+1$ from below and dropping extra powers of $\rho$. For the nonlinear difference use (1) on the two terms with factor pairs $(U_i-W_i,W_j)$ and $(U_i,U_j-W_j)$. The rescaled time integral of their product costs $T\rho^{n-1}/(n-1)$ when $n\ge2$. This proves (2) by induction. Write $a_i=A_i+\epsilon_i$, $b_i=B_i+\epsilon_i$.

## 3. Closing the infinite tail

Let $m_n$ be the supremum of $\rho^{1-n}A(U_n(t))$ over the given domain, positive times and viscosities. For $n\le K$ use $m_n\le a_n$ and the analogous component bound $b_n$. Define
$$
 S=T\sum_{\substack{1\le i,j\le K\\ i+j>K}}\frac{i}{i+j-1}a_i b_j,\qquad
 L=T\sum_{i=1}^K\left(b_i+\frac{i}{i+K}a_i\right).
$$
For $Y_N=\sum_{K<n\le N}m_n$, $Y_K=0$, the recursion implies
$$
 Y_N\le S+L Y_{N-1}+T Y_{N-1}^2 .
$$
For a high differentiated factor use $i/(i+j-1)\le1$. For a low differentiated factor and high advector use $i/(i+j-1)\le i/(i+K)$. Every factor has index at most $N-1$. Thus $S+LX+TX^2<X$ guarantees the tail bound by finite induction, with no assumption of convergence.

The following entries are strict upper bounds. Only the rational comparison before printing is used.

| $M$ | $X$ | $S+LX+TX^2$ below | $E_M$ below, defined in §4 |
|---|---|---|---|
| $3$ | $3\cdot10^{-7}$ | $2.87\cdot10^{-7}$ | $7.5\cdot10^{-7}$ |
| $7/2$ | $1.3\cdot10^{-6}$ | $1.253\cdot10^{-6}$ | $2.5\cdot10^{-6}$ |
| $4$ | $5\cdot10^{-6}$ | $4.914\cdot10^{-6}$ | $10^{-5}$ |

The check also gives $\sum_{i\le K}a_i+X<6$. Hence the series converges absolutely and uniformly in Fourier absolute norm. On smaller amplitude balls the degree factors decay geometrically by homogeneity. Since the support radius is at most the degree, every spatial derivative converges uniformly there. The integral equation then passes to the sum, and repeated differentiation gives a smooth solution on the physical ball. For each real initial velocity any Leray–Hopf solution agrees with it: the energy inequality and testing against the smooth solution bound half the squared difference by the integral of its squared norm times the integrable spatial Lipschitz norm of the smooth solution. Gronwall gives zero. For complex amplitudes strictly inside the domain the series defines a holomorphic field. Only its convergent low-shell series is needed on the outer boundary.

## 4. Scalar approximation on three complex domains

For arbitrary amplitudes define the analytic extension of (2) using initial energy $(x+y+z)/4$ and bilinear products, with opposite Fourier frequencies paired. Translation by a half-period in one direction changes the sign of exactly one amplitude. The scalar is invariant, so each homogeneous term contains only even powers of the amplitudes. Consequently it is analytic in $x,y,z$ on the open complex $\ell^1$ ball of radius 4. This also follows by grouping homogeneous terms, using their absolutely summable bounds on taking any choices of complex square roots. Continuity extends to the closed ball. No square-root derivative is used at zero.

Let $A=U_1$, $\bar A=p_1$, $Y=\sum_{n\ge3,\ n\ {\rm odd}}P_1U_n$, and $\bar Y$ its inviscid truncation through $K$ using just $t^{n-1}P_1p_n$. Here and below the operator $P_1$ selects the unit shell. The pure heat contribution cancels exactly from (2), so with $J(A,Y)=-\langle A,Y\rangle-\langle Y,Y\rangle/2$ one has
$$
 F_t=J(A,Y)(t)+2\nu\int_0^t J(A,Y)(s)\,ds .
$$
Define $a=\sqrt{M/2}$, $y_0=\sum_{3\le n\le K,\ {\rm odd}}P_n$ using the scalar bounds, and $z_0=X+\sum_{3\le n\le K,\ {\rm odd}}(\epsilon_n+\mu D_n)$. At time $t$ the $L^2$ norms of $A,\bar A$ are at most $a$, that of their difference is at most $a\mu$, and $\|\bar Y\|_2\le y_0\rho^2$, $\|Y-\bar Y\|_2\le z_0\rho^2$. Apply the triangle inequality to the bilinear expression. The difference of $F_t$ from $J(\bar A,\bar Y)(t)$ has modulus at most
$$
 \rho^2\left[
 a\mu y_0+(a+y_0+z_0/2)z_0+
 \frac{2\mu}{3}\left(a+\frac{y_0+z_0}{2}\right)(y_0+z_0)
 \right] .
$$
The factor $1/3$ comes from integrating $(s/T)^2$. The last term includes the full viscous correction after the linear cancellation.

The routine `shellpoly` computes the coefficients $h_\beta$ of $J(\bar A,\bar Y)(T)$ directly by pairing equal wave-vector indices of the stored vectors. The opposite mode has the opposite stored vector, canceling the minus sign from two imaginary units. The pair of two degree-one factors is omitted. Define
$$
 H_t(x,y,z)=\sum_{2\le|\beta|\le6} h_\beta\,\rho^{2|\beta|-2}(x,y,z)^\beta .
$$
The discarded polynomial is bounded by $\rho^2\sum_{|\beta|>6}|h_\beta|\prod_i(M\beta_i/|\beta|)^{\beta_i}$ by the same arithmetic–geometric mean estimate. Adding this sum without $\rho^2$ to the bracket above gives $E_M$. Thus $|F_t-H_t|\le E_M\rho^2$ with the table in §3. In particular (2) has no division by a possibly zero initial amplitude.

The quadratic component of $H_t$ is checked exactly as $\rho^2(xy+yz+zx)/128$. A row sum bound for the higher Hessian terms on the real triangle, after removing $\rho^2$, is
$$
 \max_i\sum_{3\le|\beta|\le6}|h_\beta|\beta_i(|\beta|-1)3^{|\beta|-2}
 < 0.0035,
$$
since each coordinate lies in $[0,3]$. This is the bound used in the concavity argument. The center interval in [the output](verification.txt) is $\sum_{2\le|\beta|\le6}h_\beta\pm 7.5\cdot10^{-7}$. The proof controls all later degrees even though the finite coefficient calculation stops at fourteen.

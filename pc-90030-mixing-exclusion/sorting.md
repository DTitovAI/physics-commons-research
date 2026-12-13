# The singular small-energy limit of the sorted objective

Use the notation and channel of [exclusion.md](exclusion.md). This second result concerns the actual 208 real initial coefficients of [PC-90030](https://github.com/OpenRSI-Foundation/physics-commons/issues/406). It is an asymptotic statement. The exclusion at target 0.10 is independent of it.

## 1. The law

Use the initial energy as squared norm on the real coefficient space. Write an initial perturbation as $\epsilon d$ with $\|d\|=1$, $E_0=\epsilon^2$, $0<\epsilon<1$. Let $w_d,\theta_d$ be the linearized vertical velocity and **unscaled** buoyancy, using the evolving laminar gradient (initial buoyancy perturbation zero). Write $f=\theta_d(T)$, $B=B(T,\cdot)$ and $\beta=B'$, $T=100$. The two wall curvatures $a_i=|B''(i)|$, $i=\pm1$, are positive by the boundary point lemma for the positive Dirichlet heat evolution of the gradient. Write $r_i=|z-i|$, $V(z)=\operatorname{Var}_x f(x,z)$, $V_i=V(i)$, and $d_i^+=[f(x',i)-f(x,i)]_+$ for two independent uniform horizontal positions. Define
$$
 \ell=\log(1/\epsilon),\qquad
 L(d)=\sum_i\frac{V_i}{8a_i},\qquad
 A(d)=-\int_0^T\langle h(T-t,z)w_d(t)\theta_d(t)\rangle\,dt ,
$$
where $h(t)=\partial_z e^{\nu t\Delta_N}z$ on the vertical interval with Neumann heat evolution. The following finite part is quadratic in $d$,
$$
 Q(d)=\tfrac14\int_{-1}^1\left(
 \frac{V(z)}{\beta(z)}
 -\sum_i\frac{V_i\,{\bf1}_{r_i<1}}{a_i r_i}\right)dz.
$$
The two terms in parentheses are integrated together. Finally let
$$
 C(d)=\sum_i\frac1{4a_i}\mathbb E\left[(d_i^+)^2
          \left(\tfrac34+\tfrac12\log(2a_i/d_i^+)\right)\right]
$$
with continuous value zero for the product at zero.

**Theorem.** Uniformly on the initial energy sphere,
$$
 \frac{D F_{\rm mix}(\epsilon d)}{\epsilon^2}
 = A(d)-Q(d)-\ell L(d)-C(d)
   + O\left(\epsilon^{1/3}(1+\ell)\right).
 \tag{1}
$$
In particular a fixed direction with nonconstant terminal linear buoyancy on even one wall gives **negative** excess mixing for all sufficiently small amplitudes. No lower bound on that amplitude range is asserted. The sign describes the change relative to the laminar diffusion reference.

Let $H$ be the symmetric matrix of $A-Q$, $K=\ker L$, and $P$ the energy-orthogonal projection onto $K$. Define
$$
 H_0=PH|_K,\quad H_{10}=(I-P)H|_K,\quad
 L_1=L|_{K^\perp},\quad \lambda=\max\operatorname{eig}(H_0).
$$
Here the same symbol $L$ denotes its symmetric matrix. The dimension of $K$ is at least 176. If $E$ is the top eigenspace of $H_0$, put
$$
 \eta=\max_{\substack{x\in E\\\|x\|=1}}
       (H_{10}x,L_1^{-1}H_{10}x)
$$
with value zero if $K^\perp=0$. Then
$$
 \max_{\|d\|=1} F_{\rm mix}(\epsilon d)
 = \frac{\epsilon^2}{D}\left[
 \lambda+\frac{\eta}{\ell}
 +O\left(\frac{1+\log\ell}{\ell^2}\right)\right].
 \tag{2}
$$
Every optimizing direction has distance $O(1/\ell)$ to $K$. If $\lambda>0$, the infimum energy required for a positive target $\rho\downarrow0$ satisfies
$$
 E_*(\rho)=\frac{D\rho}{\lambda}
 \left[1-\frac{2\eta}{\lambda\log(1/\rho)}
 +O\left(\frac{1+\log\log(1/\rho)}{\log^2(1/\rho)}\right)\right].
 \tag{3}
$$
The sign hypothesis in (3) is explicit. The numerical tests at the end are not used as a proof of that sign, of wall rank or of which frequency wins.

## 2. From the PDE to a two-parcel integral

The disturbance is $\epsilon$ times the linear solution plus $O(\epsilon^2)$ uniformly in time in $H^1$ and at the deadline for the scalar in $C^0$. Here is one way to justify the estimates. Use the Stokes and scalar Neumann generators shifted by the identity, denoted together by $A_0$. Their square-root form space is $H^1$ with the velocity constraints. Interpolation into $H^{1/2}$ gives $D(A_0^{1/4})\hookrightarrow L^4$. Products $v\cdot\nabla a$ therefore map two form-space inputs boundedly into the dual of $D(A_0^{1/4})$ by Hölder. The heat operators then map into the form space with norm bounded by $C_T t^{-3/4}$ by spectral calculus. The smooth laminar linear terms have the same bound. In the mild equation on $C_tD(A_0^{1/2})$ the linear Volterra term has bounded inverse after subtraction from identity (use the norm with factor $e^{-ct}$ for large $c$). The quadratic term is bounded bilinear, so contraction in a ball of radius $O(\epsilon)$ gives the expansion. For the scalar the same convolution gains another $1/4$ spatial derivative, with integrable exponent $7/8$. The cosine/Fourier representation of the Neumann operator gives $H^{5/4}\hookrightarrow C^0$. All constants are uniform since the initial class is finite dimensional. The linear scalar $f$ is uniformly Lipschitz in $z$. Indeed there are only eight nonzero positive horizontal frequencies, the linear form norm is bounded, and the one-dimensional scalar equation has bounded source. The reflected Neumann heat kernel has derivative with integrated absolute value $O(t^{-1/2})$. In particular $Q$ is finite.

Write $\theta=b-B(t)$ for the actual perturbation. Incompressibility and wall tangency give zero horizontal mean for $w$ at every height. Testing the scalar equation by the backward Neumann heat evolution of $z$, the terms with $U$ and $B(t)$ drop out, so that
$$
 -\langle z\theta(T)\rangle=-\int_0^T\langle h(T-t,z)w\theta\rangle\,dt
       =\epsilon^2 A(d)+O(\epsilon^3).
$$
Here $h$ is the Dirichlet heat evolution of 1, bounded by 1.

For independent parcels with uniform area measure and buoyancy values $b,b'$, the sorted correlation is $\mathbb E|b-b'|/2$. Indeed sort the quantile function on $[0,1]$ and integrate its differences over the ordered triangle. This works also with ties. The unsorted correlation equals $\mathbb E[\operatorname{sign}(z-z')(b-b')]/2$. Thus the cost subtracted from the unsorted gain is exactly
$$
 \mathcal R=\tfrac12\int_{-1}^1 dz\int_{-1}^{z} dz'\,
       \mathbb E_{x,x'}[b(x',z')-b(x,z)]_+ .
 \tag{4}
$$

## 3. Matching the two walls to the interior

Use the nearer-to-wall parcel to parameterize a pair in each half of the interval. Pairs straddling zero can contribute only within $O(\epsilon)$ of zero on both sides and contribute $O(\epsilon^3)$. In either half write $0\le r\le s\le1$ for the ordered distances from that wall. The unperturbed positive difference is the integral of the local slope from $r$ to $s$ and is at least $c(s^2-r^2)$, since $\beta$ is positive inside with simple zeros. Hence the possible support has area $O(\epsilon(1+\ell))$. Replacing the actual perturbation by $\epsilon f$ in (4) costs $O(\epsilon^3(1+\ell))$ by the Lipschitz bound on the positive part. Exchange $x,x'$ as necessary on the two sides.

Set $\delta=\epsilon^{1/3}$. For $r\ge\delta$ one has $s-r\le C\epsilon/r$. Freeze the perturbation difference at distance $r$ and the slope at its value there. The errors in the integrand are at most $C(\epsilon(s-r)+(s-r)^2)$, and both the old and new integrands vanish outside the same enlarged strip. The resulting integrated error is $O(\epsilon^3/\delta^2)$. Extending the $s$ integral past the midpoint in this local formula costs $O(\epsilon^3)$. Integration of the positive part of a line gives the outer term
$$
 \frac{\epsilon^2}4\int_{\min_i r_i\ge\delta}\frac{V(z)}{\beta(z)}\,dz ,
$$
since the expected squared positive difference of independent copies equals the variance.

For $r<\delta$, the possible support has $s\le2\delta$ for sufficiently small $\epsilon$. Replace the two perturbation values by their wall values and the base difference by $a_i(s^2-r^2)/2$. The error is at most $C\epsilon\delta$ on the enlarged support because the relative slope error is $O(\delta)$. The integrated error is $O(\epsilon^2\delta(1+\ell))$. For $H=\epsilon d_i^+$ and $a=a_i$ the model integral before the factor $1/2$ is
$$
 I(H)=\int_0^\delta dr \int_r^\infty [H-a(s^2-r^2)/2]_+\,ds .
$$
It has derivative $\int_0^\delta(\sqrt{r^2+2H/a}-r)\,dr$. Integrating the elementary square-root formula, then integrating from $0$ to $H$, gives
$$
 I(H)=\frac{H^2}{2a}\left(\frac34+\log(\delta\sqrt{2a/H})\right)
        +O(H^3/\delta^2).
$$
The remainder holds uniformly for bounded $d_i^+$, including zero by continuity. For example expand the derivative as $(H/a)(1/2+\log(\delta\sqrt{2a/H}))+O(H^2/\delta^2)$. The $\log\delta$ terms cancel those in the outer integral. Extending its regularized integrand to both endpoints costs $O(\epsilon^2\delta)$. Subtracting (4) from the unsorted gain proves (1), with the sign shown.

## 4. Optimization

Linearized flow preserves horizontal frequencies. Each wall value has at most sixteen real coefficients, with zero horizontal mean. Thus the real linear wall map has rank at most 32, giving the stated dimension. Its kernel is exactly $K$. The quadratic forms $H,L$ are translation invariant and split by horizontal index into eight complex Hermitian blocks of dimension 13. Each splits again by vertical stream parity into 7 and 6 since the gradient and the auxiliary heat weight are even. The initial clamped stream polynomials of degree at most 16 equal the span of the twice-integrated Legendre modes of indices 2 through 14, by the two endpoint conditions at each wall. Within each parity just one complex wall row is required because the other is determined by reflection.

The finite wall term $C$ only depends on $y=(I-P)d$. With $s=\|y\|$ it is $O(s^2(1+|\log s|))$ uniformly, by factoring $s$ out of the differences. In particular its absolute value is at most a constant times $s$ on the unit ball. Comparison with a top vector in $K$ shows that a maximizer in (1) has $s=O(1/\ell)$. Indeed when the complement is nonempty its quadratic penalty is at least $c\ell s^2$, its possible gain at most $C_1s+C_2\epsilon^{1/3}(1+\ell)$. The case of no complement is immediate.

Now write $d=\sqrt{1-s^2}\,x+y$ with $x\in K$ of norm one. Completing the square in
$2(y,H_{10}x)-\ell(y,L_1y)$ gives the upper correction
$(H_{10}x,L_1^{-1}H_{10}x)/\ell$, attained in this expression by $y=L_1^{-1}H_{10}x/\ell$. All omitted terms cost $O((1+\log\ell)/\ell^2)$. The maximum of the corrected quadratic form on $K$ is $\lambda+\eta/\ell+O(1/\ell^2)$. For the upper bound, a distance $r$ to the top subspace costs at least the spectral gap times $r^2$ and adds at most $O(r/\ell)$ to the correction. If the whole kernel is the top subspace no gap is needed. Testing on a maximizing top vector gives the reverse bound. This proves (2). When $\lambda>0$, continuity and (2) show that first attainment of a small target has energy asymptotic to $D\rho/\lambda$. Substitute this in the logarithm in (2) at first attainment to get (3). Monotonicity of an individual direction is unnecessary.

## 5. Numerical orientation

[diagnostic.py](diagnostic.py) uses a separate scalar cosine/sine Neumann basis, the clamped stream basis, implicit midpoint in time and Gauss–Legendre quadrature. For a complex amplitude plus its conjugate the initial energy is the squared norm of the complex velocity coefficient in the vertical average. The real-field pairing therefore has the factor two used in the flux, and $Q$ on the wall kernel is the vertical average of $|f_k|^2/\beta$. The two heat profiles use their cosine series. No optimization at finite disturbance amplitude is performed.

In [three refinements](diagnostic.txt) the largest computed constrained slope $\lambda/D$ is in the even stream block at $n=3$ and changes from 9.11123 to 9.11230 to 9.11244. Several terminal wall rows are very small, so their numerical null spaces can be sensitive. These figures do not certify the infinite-dimensional linear evolution or a positive lower bound on the slope. In particular extrapolating this limit to a 10% target would be unjustified.

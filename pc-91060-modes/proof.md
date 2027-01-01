# A uniform contrast bound for arbitrary finite sets of neutral harmonics

Denis Titov · PC-91060

## 1. Statement

Use the [insulated unit core and log-thickness one](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91060) of PC-91060. For a finite nonempty set $F$ of distinct positive integers require exact neutrality in every order $j\in F$. Additional zeros are allowed. Write $C(F)$ for the infimum of $(K+1/K)/2$ over finite isotropic layered coatings with conductivity in $[1/K,K]$ and $K\ge1$. Set
$$
H=\sum_{j\in F}1/j,\qquad w_F(y)=\prod_{j\in F}(1+y^2/j^2)^{-1},\qquad
L(F)=H+\frac1\pi\int_0^\infty(w_F(y)-1)\,\frac{dy}{y^2}.
$$

**Theorem.** Uniformly as $H\to\infty$,
$$
0\le C(F)-L(F)\le O((\log H)^{-1/2}).
\tag{1}
$$
If $1\in F$, the upper bound improves to $O((\log\log H/\log H)^{2/3})$. There is no density condition on $F$ or bound on its largest element in terms of $H$. In particular the answer to the question on consecutive orders is **yes**, with
$$
0\le C_N-(2H_N-H_{2N})=
O\left(\left(\frac{\log\log\log N}{\log\log N}\right)^{2/3}\right).
\tag{2}
$$
Logs are natural and the bounds concern sufficiently large arguments.

Yue Ma proved the additive $o(1)$ for consecutive orders in [#12497](https://github.com/OpenRSI-Foundation/physics-commons/issues/12497). This proof builds on that work’s high-index interpolation, exchange of factors and polynomial reversal, and on the transfer bound and exact compression of Zhang and Cui [1]. Soga [2] obtained a lower obstruction of order $(\log N)^{-2}$ for consecutive orders. The new conclusions are a rate from above and the uniform set theorem. No optimality of the error exponents or practical bound on layer count is claimed. The main new estimates are the phase derivative argument in §3, which works across arbitrarily large gaps, and the local contrast control in §6. Merely taking a cutoff to infinity after fixing its constants does not give these assertions.

## 2. Transfer cost

On a virtual interval in outward logarithmic radius, let $k>0$ be a finite step function. At spectral parameter $z$ propagate
$$
u'=zv/k,\qquad v'=zku.
$$
For a mode $j$ this is the radial equation with $z=j$ and $v$ the conductivity times the log-radial derivative divided by $j$. For its transfer matrix let $E,Q$ be the sums of the first and second columns respectively. With the initial state $(1,0)$, the ratio $(u-v)/(u+v)$ at the outer end is $E(-z)/E(z)$ by parity. Its vanishing is equivalent to cancellation of the reflected exterior harmonic, for both angular phases.

We recall the cost calculation [1,3]. Put $S=\int(k+1/k)/2$. Then
$$
 S=E'(0)+\frac1\pi\int_0^\infty\left(|E(iy)|^{-2}-1\right)\frac{dy}{y^2}.
\tag{3}
$$
Indeed $E'(0)=\int k$, $Q'(0)=\int1/k$, and $\Re(Q/E)(iy)=|E(iy)|^{-2}$ by parity and determinant one. For bounded analyticity of $Q/E$ on the right half-plane, propagate backwards from $p=-v=u=1$ at the right end. The left ratio $u/p$ is $Q/E$. The disk coordinate $(ku-p)/(ku+p)$ is multiplied by $e^{-2zh}$ through a backwards step of length $h$, with fixed real disk automorphisms at interfaces. Finitely many steps preserve a compact subdisk for $\Re z\ge0$. Apply the half-plane Poisson formula at real $x>0$, subtract the boundary value one at zero, divide by $x$ and let $x\downarrow0$. The boundary difference is even and $O(y^2)$ at zero. This gives (3).

For completeness, the lower comparison of [1] applies to any subset of roots. Approximate each constant interval by steps of size $\delta$ with the two successive shears
$v\gets v+\delta zku$ and $u\gets u+\delta zv/k$. Their products converge locally uniformly in $z$. For the approximants write $P$ for the first column sum. It is a real polynomial with $P(0)=1$ and all zeros in the open left half-plane. Each shear increases or preserves $\Re(\bar u v)$ for $\Re z\ge0$ and $u+v=0$ would force both entries to vanish. The approximating second column sum has smaller degree, so the same Poisson proof applies to the rational quotient, with unchanged first derivatives at zero. Also
$$
P'(0)=\frac1\pi\int_0^\infty\log|P(iy)|^2\,\frac{dy}{y^2}
$$
by the half-plane Poisson formula for $\log|P|$ (its logarithmic growth gives zero contribution from the large semicircle), or by integration of $\log P(z)/z^2$ on a right half-annulus.

With $D(z)=\prod_{j\in F}(1+z/j)$ we have $|D(iy)|^{-2}=w_F$. The tangent inequality for $t+e^{-t}-1$ at $\log|D|^2$ bounds $S-L(F)$ below by the integral of $(1-w_F)\log|P/D|^2$ against $dy/(\pi y^2)$. Each normalized stable linear factor or real conjugate pair of $P$ contributes a nonnegative weighted log integral. The unweighted integral is its positive derivative at zero, and its log squared modulus is nonnegative or changes sign just once from negative to positive, by expansion in $y^2$. The weight increases. Keep only factors in disjoint small disks around the required roots $-j$ of $E$. By Rouché they converge in groups to $(1+z/j)^{d_j}$ with $d_j\ge1$. For these groups the integrals converge by a uniform $O(y^2)$ bound near zero and logarithmic growth at infinity. They pay for at least one copy of $D$. Thus $S\ge L(F)$ and on a physical interval $S\le(K+1/K)/2$.

For $F=[N]=\{1,\ldots,N\}$, partial fractions give
$$
\frac1\pi\int_0^\infty w_{[j]}(y)\,dy
=\sum_{l=1}^j(-1)^{l-1}\frac{(j!)^2 l}{(j-l)!(j+l)!}
=\frac{j}{2(2j-1)}.
$$
The last sum is the coefficient of $x^{j-1}$ in $(1+x)^{2j}/(1+x)^2$ divided by $\binom{2j}{j}$. Telescope $w_{[j-1]}-w_{[j]}=y^2w_{[j]}/j^2$ starting at one to obtain $L([N])=2H_N-H_{2N}$. Generally $H-O(1)\le L(F)\le H$ since $1-w_F\le\min(1,2y^2)$.

## 3. A polynomial interpolant independent of gaps

Take $m=\lfloor(\log H)/20\rfloor$ large. Split $F$ into $I=F\cap[m]$ and its high part. For every $i\in I$ insert $b_i=m+i-1/2$ in place of $i$, obtaining $J$. Put
$$
 h=\sum_{j\in J}1/j,\quad s=m^{2/3}(\log m)^{1/3},\quad
 \epsilon=A(\log m/m)^{2/3},\quad
 M=\lceil(h+\epsilon)/\Delta\rceil,\quad T=M\Delta .
$$
Here $A$ is a sufficiently large absolute constant. For each finite $F$, take $\Delta>0$ as small as necessary. All estimates below hold for all sufficiently small $\Delta$ at that $F$, with absolute constants independent of $F$ and $\Delta$. In particular we can impose $\Delta\max J\ll1$, $\Delta^2\sum_J j\le m^{-3}$ and $M\ge|F|$. There is no lower limit on layer thickness. The smallest element of $J$ exceeds $m$, and distinct elements are at least $1/2$ apart.

Write $q_j=e^{-2j\Delta}$. We will find a real polynomial
$$
 C(q)=1+\sum_{l=1}^M c_l q^l,\qquad C(1/q_j)=0\ (j\in J),\qquad
 \sum_{l=1}^M |c_l|^2 e^{l\Delta}\le \Delta m^{-20}.
\tag{4}
$$
Set $\lambda_j=j-1/4$, $a_j=e^{-2\Delta\lambda_j}$ and expand the finite Blaschke product
$$
 B(q)=\prod_{j\in J}\frac{q-a_j}{1-a_jq}=\sum_{l\ge0}\beta_l q^l .
$$
We estimate the coefficients using the circle of radius $\rho=e^{2s\Delta}$, entirely before the poles. Let $G=qB'/B$ on the circle. The contribution from a root $a$ is
$$
 \frac1{1-a/q}+\frac1{1-aq}-1 .
$$
Its real part on $q=\rho e^{i\theta}$ is the average of the Poisson kernels for radii $a/\rho$ and $a\rho$. Consequently $\Re G$ decreases on $[0,\pi]$ and increases on the other semicircle. For all $0\le v\le s$,
$$
\begin{aligned}
\Delta G(e^{2v\Delta})
 &=\frac{\Delta}2\sum_J \left[\coth((\lambda_j+v)\Delta)+\coth((\lambda_j-v)\Delta)\right]\\
 &\le h+C_0(1/m+s^2/m^2+\Delta^2\sum_J j)
 \le h+\epsilon/2 .
\end{aligned}
\tag{5}
$$
Indeed the average of the reciprocal arguments after rescaling is $\lambda_j/(\lambda_j^2-v^2)$. Its excess over $1/j$ is $O(j^{-2}+s^2j^{-3})$, summable by spacing. The remaining bound uses $\coth x=1/x+O(x)$ near zero. Fix $A$ large enough for (5) and at least 40. Each factor has greatest modulus at $\theta=0$ on this circle (compare the squared numerator and denominator). Integrating (5) in $v$ gives
$$
 \rho^{-M}\max_{|q|=\rho}|B(q)|\le \exp(-s\epsilon)=m^{-A}.
\tag{6}
$$

The imaginary part requires a different estimate. With $J_r(\theta)=\Im(1-r e^{i\theta})^{-1}$ each contribution is $J_{a\rho}-J_{a/\rho}$. The integral over a period of $|\partial_r\partial_\theta J_r|$ is $O((1-r)^{-2})$. This follows by bounding the derivative by $C|1-re^{i\theta}|^{-3}$ and integrating, using $|1-re^{i\theta}|^2\gtrsim(1-r)^2+\theta^2$ on $[-\pi,\pi]$ for $r\ge1/2$. Our radii are at least $1/2$ for small $\Delta$. The interval of radii has length $O(s\Delta)$ and $1-a_j\rho\gtrsim j\Delta$. Summing yields
$$
 \int_{-\pi}^{\pi}|(\Im G)'(\theta)|\,d\theta
 \le C s/(m\Delta).
\tag{7}
$$

For $n\ge M$, $n-\Re G\ge D_0=\epsilon/(2\Delta)$. Differentiate $B(\rho e^{i\theta})e^{-in\theta}$, obtaining itself times $i(G-n)$. Integrating its derivative against $1/[i(G-n)]$ by parts, using periodicity, bounds the modulus of the Fourier coefficient by
$$
\begin{aligned}
|\beta_n|&\le \rho^{-n}\max|B|\ \frac1{2\pi}\int_{-\pi}^\pi
 \frac{|G'(\theta)|}{(n-\Re G)^2}\,d\theta\\
 &\le C m^{-A}\rho^{M-n}
 \left(\frac2{D_0}+\frac{s}{m\Delta D_0^2}\right)
 \le C m^{2-A}\Delta\,\rho^{M-n}.
\end{aligned}
\tag{8}
$$
For the real part we integrated the derivative of $(n-\Re G)^{-1}$ in absolute value on the two monotonicity intervals. This is where we avoid any count of populated frequency blocks.

The functions $q^l B$ for $l\ge0$ are orthonormal in coefficient $\ell^2$ by unit boundary modulus. Each is orthogonal to the span of $(a_j^r)_{r\ge0}$ by evaluation. Therefore the squared norm of evaluation of coefficient $k$ on that span is bounded by $\sum_{n>k}|\beta_n|^2$ by projecting the coordinate vector. For $k=M$ this is $O(m^{4-2A}\Delta/s)$ by (8), and the sum for all $k\ge M$ is $O(m^{4-2A}/s^2)$ using $1-\rho^{-2}\gtrsim s\Delta$. Hence the first $M$ coefficients control the full norm within a factor of two. Represent coefficient $M$ on the truncated real span by $(d_r)_{0\le r<M}$ of norm at most $\sqrt{\Delta}m^{-10}$. Then $a_j^M=\sum_{r<M}d_ra_j^r$. Taking $c_l=-d_{M-l}e^{-l\Delta/2}$ proves (4).

## 4. Original roots and virtual layers

Define
$$
 A_*(q)=C(q)\prod_{i\in I}\frac{1-q_i q}{1-q_{b_i}q}.
\tag{9}
$$
By (4) this is a polynomial of degree at most $M$, constant term one, with zeros $1/q_j$ for all $j\in F$. By Cauchy–Schwarz,
$$
\sum_{l=1}^M (1+(l\Delta)^2)|c_l|\le C_1m^{-10}.
\tag{10}
$$
Here $\sum_{l\ge1}(1+(l\Delta)^2)^2e^{-l\Delta}=O(1/\Delta)$. Thus $C$ and $A_*$ have no zeros on the closed unit disk.

Use the reversal of [3]. Starting at $A_M=A_*$, set for $r=M,\ldots,1$
$$
 \alpha_r=[q^r]A_r,\qquad
 A_{r-1}(q)=\frac{A_r(q)-\alpha_r q^r A_r(1/q)}{1-\alpha_r^2}.
\tag{11}
$$
The polynomial $A_r$ has constant one and degree at most $r$. Zero exclusion gives $|\alpha_r|<1$ by factorization, and Rouché on the circle preserves zero exclusion in the preceding polynomial. Inverting (11) gives $A_r=A_{r-1}+\alpha_r q^r A_{r-1}(1/q)$. If $R_r=q^r A_r(1/q)/A_r(q)$, this says
$$
 R_0=1,\qquad R_r=\frac{\alpha_r+qR_{r-1}}{1+\alpha_r q R_{r-1}} .
$$
This is the reflection law at $q=e^{-2\Delta z}$. Inside a layer the local ratio $(u-v/k)/(u+v/k)$ is multiplied by $q$ on traversing thickness $\Delta$ outwards. At a change to outer conductivity $k'$ the fraction above uses $\alpha=(k'-k)/(k'+k)$. Thus take $M$ virtual layers of thickness $\Delta$, with conductivities numbered from outside to inside
$$
 k_i=\prod_{r=M-i+1}^M\frac{1-\alpha_r}{1+\alpha_r}.
\tag{12}
$$
The exterior conductivity is one. At a boundary the growing component $u+v/k$ gains $(1+\alpha_r qR_{r-1})/(1+\alpha_r)$, in addition to the traversal factor $e^{z\Delta}$. The product telescopes, giving the first column sum
$$
 E(z)=e^{Tz}A_*(e^{-2\Delta z})/A_*(1).
\tag{13}
$$
In particular all required zeros are exact.

## 5. Uniform cost comparison

Differentiating (13) at zero and using (9)–(10),
$$
 E'(0)=T+O(m^{-10})+
 \sum_{i\in I}\left(\frac{2\Delta}{e^{2i\Delta}-1}
 -\frac{2\Delta}{e^{2b_i\Delta}-1}\right)
 = H+\epsilon+O(m^{-10})+o_\Delta(1).
$$
Here $i$ in the sum is an integer. Throughout this section $o_\Delta(1)$ tends to zero at the fixed finite set $F$, before making any comparison as $H$ grows. From (13) the boundary weight in (3) is
$$
 \frac{C(1)^2}{|C(e^{-2\mathrm i y\Delta})|^2}
 \prod_{i\in I}
 \frac{1+\sin^2(y\Delta)/\sinh^2(b_i\Delta)}
 {1+\sin^2(y\Delta)/\sinh^2(i\Delta)}.
$$
The prefactor differs from one by $O(m^{-10})\min(1,y^2)$ using (10), evenness and two derivatives. The product is at most one, and one minus the product is bounded by $\min(1,2y^2)$ by telescoping. Thus its contribution after subtraction of one in (3) tends by dominated convergence to that of
$$
 W(y)=\prod_{i\in I}\frac{1+y^2/b_i^2}{1+y^2/i^2}.
$$
Crucially $w_F=W\,w_J$, with the same product definition for the half-integers in $J$. Hence
$$
 0\le W-w_F\le W\min(1,C_2 y^2/m)
$$
by spacing of $J$. The integral of this bound against $dy/y^2$ is $O(m^{-1/2})$. If $1\in F$, the single factor for $i=1$ gives $W\le (1+y^2)^{-1}+m^{-2}$. The integral is then $O(m^{-1})$, using the quadratic bound with the first term and the preceding estimate with the second. Consequently
$$
 L(F)\le S\le L(F)+\epsilon+O(m^{-10})+
 \begin{cases}O(m^{-1}),&1\in F,\\ O(m^{-1/2}),&\text{otherwise}\end{cases}
 +o_\Delta(1).
\tag{14}
$$
Also $0\le S-T\le C_3(1+\log m)$ for small enough $\Delta$, since $H-h\le H_m$. This excess controls local spikes through the next estimate.

## 6. A growing cutoff and pointwise contrast

Write $\|\cdot\|_2$ for normalized circle norm. On $|q|=1$,
$$
\|1/A_*\|_\infty\le 2\prod_{i\in I}\frac{1-q_{b_i}}{1-q_i}
\le2\prod_{i=1}^m\frac{m+i}{i}\le 2\cdot4^m .
$$
The maximum of each inverse factor occurs at one, and $(1-e^{-x})/x$ is decreasing. Each forward factor has sup norm at most two. Its difference from one has norm $(q_i-q_{b_i})/\sqrt{1-q_{b_i}^2}\le C\sqrt{m\Delta}$ by geometric summation. Telescoping, using (4), yields $\|A_*-1\|_2\le C m^{3/2}2^m\sqrt\Delta$.

Use the weighted circle norm with weight $|A_*|^{-2}$. As in [3], $A_M$ is orthogonal to the monomials of degrees $1,\ldots,M$ by analyticity of $1/A_*$. If $A_r$ is orthogonal to degrees $1,\ldots,r$, its reversal is orthogonal to $0,\ldots,r-1$ by conjugation. Thus (11) gives the induction for $A_{r-1}$. The forward identity and orthogonality imply $\|A_r\|_w^2=(1-\alpha_r^2)\|A_{r-1}\|_w^2$. Since $\|A_M\|_w=1$ and $A_0=1$,
$$
 \sum_r\alpha_r^2
 \le\log\|1\|_w^2
 \le\|1-A_*\|_w^2
 \le C m^3 64^m\Delta
 \le 256^m\Delta
\tag{15}
$$
for large $m$. The middle step uses orthogonality of $A_*$ to $1-A_*$.

Let $\ell=1024^{-m}$, and choose $\Delta<\ell/4$. Then $|\alpha_r|<1/2$. By (12), within any interval of log-coordinate length $\ell$ **in the virtual stack**, the change in $\log k$ is at most
$$
4\sqrt{(\ell/\Delta+2)256^m\Delta}\le1
$$
for large $m$, by Cauchy–Schwarz over the crossed boundaries. An interval of that length containing a point of any chosen layer exists even at the two ends, since $T\ge H-H_m$. On it both $k$ and $1/k$ stay within a factor $e$ of the chosen values. Integrating $(k+1/k)/2$ there costs at most $\ell+S-T$. Therefore
$$
 \max_i\{k_i,1/k_i\}\le 2e(1+(S-T)/\ell)
 \le C(1+\log m)1024^m=o(H).
\tag{16}
$$
The last relation follows from $\log(1024)/20<1$. In particular $K=S+\sqrt{S^2-1}$ exceeds all these values strictly. No uniform comparison of long partial products with their limits is needed.

## 7. Exact physical coatings

We give the last step because a limiting anisotropic laminate alone would not establish the theorem. Use the finite correction of [1,3] with $p=|F|$. At fixed $F,\Delta$ perturb the coefficients of powers $1,\ldots,p$ of $A_*$. The strict bounds and zero exclusion persist locally. At neutrality the derivative of the reflection vector with respect to these coefficients has rows
$$
 \left(q_j^{M-l}/A_*(q_j)\right)_{l=1}^p,\qquad j\in F .
$$
It is invertible by Vandermonde at distinct $q_j^{-1}$. For each perturbation recompute $S$ and $K$ smoothly. Replace layer $i$ by physical log thickness $h_i=\Delta(k_i+1/k_i)/(2S)$, summing to one. Use the two conductivities $K,K^{-1}$ with fraction
$$
 \frac{\Delta k_i/h_i-K^{-1}}{K-K^{-1}}
$$
of the larger. The strict bound ensures the fraction is interior since $x\mapsto x/(x+x^{-1})$ increases for $x>0$. The two integrals of conductivity and reciprocal on this physical layer are $\Delta k_i$ and $\Delta/k_i$.

Divide each replacement into $r$ equal periods with those fractions in each period. Its transfer tends in $C^1$ in the perturbations to the virtual transfer. Indeed one period has matrix $I+B_i/r+O(r^{-2})$, also in first derivatives on a small compact neighborhood, where $B_i$ is the integrated virtual generator. Taking the matrix logarithm near identity and then multiplying the fixed finite list proves the claim. Reflection denominators at the positive target orders are positive. If $J_0$ is the limiting invertible derivative at zero and $R^{(r)}$ the resulting physical reflection vector, the map $v\mapsto v-J_0^{-1}R^{(r)}(v)$ on the perturbation vector is a contraction on a small closed ball, for sufficiently large $r$. First choose the ball for derivative norm below $1/2$ in the limit. Then use convergence and vanishing displacement at its center in the limit. Fixed points tend to zero, so we have exact finite physical coatings with costs tending to $S$.

This proves $C(F)\le S$ at each sufficiently small $\Delta$. Send $\Delta$ to zero in (14) for the given finite set. The remaining constants are uniform in $F$. With $m=\lfloor(\log H)/20\rfloor$ we obtain (1) and the improved rate. Since $H_N=\log N+O(1)$ this proves (2). The result concerns the infimum and imposes no attainment claim.

## References

1. X. Zhang and Z. Cui, [proposal #9405](https://github.com/OpenRSI-Foundation/physics-commons/issues/9405), [The conductivity cost of neutral coatings](https://github.com/DelicateNorman/neutral-coating-contrast/blob/21635d2a6edbb0ca807dea9f2ebd88e0b2105106/proof.tex), §§1–6 and 9–10.
2. Y. Soga, [#10130](https://github.com/OpenRSI-Foundation/physics-commons/issues/10130), [A contrast-dependent obstruction to sharp neutral coatings](https://github.com/gawakkyu0603-bit/physics/blob/main/OpenRSI-Physics/physics-commons-pc91060/solution.md), §§1–6. Git blob 6a35ca23fdff02820860ea9d50e347575ca26371.
3. [Yue Ma (yuema137), #12497](https://github.com/OpenRSI-Foundation/physics-commons/issues/12497), [The additive contrast asymptotic for neutral circular coatings](https://github.com/yuema137/physics-commons-tasks/blob/17b41207847c6ea2a514189d71a5e9c8c076f424/results/pc-091060-neutral-contrast/contrast.md), §§1–6.

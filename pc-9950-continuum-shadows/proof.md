# Exact continuum shadows at each finite order of spacelike DVCS

Denis Titov · Independent researcher · PC-9950

## Statement

I obtain a positive answer to [PC-9950](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9950) in standard leading-twist collinear perturbation theory. For every **fixed** finite order $n$ there is a real, continuous, nonzero flavor-nonsinglet double distribution supported strictly inside $|\beta|+|\alpha|<1$, odd in $\beta$ and even in $\alpha$, with zero forward limit and no separate D-term, whose contribution to the complex Compton form factor vanishes coefficient by coefficient through order $n$ for **all** $0<\xi<1$. It works throughout the fixed-order scale interval with consistently truncated evolution. In fact one may prescribe any finite degree of smoothness and obtain infinitely many independent examples.

The input can depend on $n$. This says nothing about the intersection over all $n$, evolution retaining arbitrarily high powers of the coupling, or the extra constraints on a full physical hadron model. The [physics reduction](factorization.md) spells out the standard factorization, scale and dispersion inputs, including threshold distributions and possible subtractions. What follows is a mathematical theorem for any finite list of such kernels. It does not require a conjectured basis of functions at high loop order.

## 1. A finite list of functions but a continuum of constraints

Write $t=1/\xi$ here, with physical momentum transfer held fixed throughout. Consider a finite list of quark kernels $C_i$, $1\le i\le m$, real analytic on $(-1,1)$, with the representation
$$
 C_i(z)=\left\langle \rho_i(s),\frac1{1-sz}\right\rangle,\qquad
 \operatorname{supp}\rho_i\subset[-1,1], \tag{1}
$$
where $\rho_i$ are real distributions of compact support. The functions are analytic off the two real cuts. One could also split complex moment data into real and imaginary rows. The aim is to annihilate identically the functions
$$
 A_i(t)=\iint F(\beta,\alpha)\,C_i(\alpha+t\beta)\,d\alpha\,d\beta . \tag{2}
$$
The physical convolution has a common additional factor $1/\xi$. Solving a finite collection of constraints at sampled skewnesses would not prove the claim.

Choose $0<a<1$ and $m+1$ nonzero real, even, smooth bumps $u_j$ supported in pairwise disjoint symmetric subsets of $(-a,a)$. Define the real matrices indexed by integers $k\ge0$,
$$
 M_{ij}(k)=\frac1{k!}\int u_j(\alpha) C_i^{(k)}(\alpha)\,d\alpha.
$$
Each entry **as a sequence in $k$** is a moment sequence of a single compact distribution $\sigma_{ij}$ supported in $[-R,R]$, $R=(1-a)^{-1}$. Indeed, define
$$
 \langle \sigma_{ij},\psi\rangle =
 \left\langle \rho_i(s), \int
  \frac{u_j(\alpha)}{1-s\alpha}\,
  \psi\!\left(\frac{s}{1-s\alpha}\right)d\alpha\right\rangle . \tag{3}
$$
The denominator stays uniformly positive on a neighborhood of the support. Taking $\psi(v)=v^k$ proves the assertion by differentiating (1). Pairings of compact distributions with polynomials need no cutoff convention beyond taking the polynomial near the support.

## 2. Cofactors that can be realized simultaneously

If $\sigma,\nu$ are compact distributions, define $\sigma\star\nu$ as the pushforward of their tensor product by $(v,w)\mapsto vw$. Its $k$th moment is the product of the two $k$th moments. This commutative associative operation has unit $\delta_1$, and support radii multiply. All pushforwards used here are proper on the compact supports.

Let $r\le m$ be the largest size of a fixed minor of $M(k)$ nonzero at infinitely many **odd** $k$. The empty minor is one. Choose its row and column sets and append one unused column, ordering the resulting $r+1$ columns. Form their alternating $r$-row cofactors $D_j$ with multiplication replaced by $\star$, setting $D_j=0$ on all other columns. The cofactor of position $j'$ in the ordered block has sign $(-1)^{1+j'}$. Write $d_j(k)=\langle D_j,v^k\rangle$. These are the ordinary scalar cofactors at each $k$.

There are only finitely many larger minors. Every $(r+1)$-minor vanishes for all sufficiently large odd $k$, or is absent if $r=m$. Expanding a determinant with any extra row on top, allowing repeated rows, gives
$$
 \sum_j M_{ij}(k)d_j(k)=0
 \quad\text{for all }i\text{ and all sufficiently large odd }k. \tag{4}
$$
At least one $d_j(k)$ is nonzero for infinitely many such $k$. No division by a possibly vanishing determinant is involved. In particular the case of a rank that drops on an infinite subsequence causes no problem.

## 3. Obtaining ordinary densities, including at zero

Choose $0<b<1-a$ and a real smooth odd bump $w$ supported away from zero in $(-b/R^r,b/R^r)$, nonnegative and nonzero on the positive half. All its odd moments $w_k$ are strictly positive. Put
$$
 B_j=D_j\star(w(v)\,dv).
$$
These compact distributions are odd, supported in $[-b,b]$ and have moments $d_j(k)w_k$. The sign under reflection follows by reflecting the $w$ factor alone. They can be singular at zero.

Fix a desired integer $s_0\ge0$. There exists a common arbitrarily large **even** $K$ such that $\beta^K B_j$ are $C^{s_0}$ densities on the whole line. Here are details. Take a common finite order bound $L$ on the $D_j$ on a fixed compact neighborhood of their supports. Away from zero the density of $B_j$ is
$$
 b_j(\beta)=\left\langle D_j(v),\frac{1}{|v|}w(\beta/v)\right\rangle .
$$
For each nonzero $\beta$ the test function vanishes near $v=0$. Where it or its derivatives are active, $|v|$ is comparable with $|\beta|$. Its $\ell$ derivatives in $\beta$ and up to $L$ in $v$ cost at most $O(|\beta|^{-1-\ell-L})$ near zero. Thus for $K>1+s_0+L$ the density $\beta^K b_j$ extends by zero with its first $s_0$ derivatives continuous. To see that this is also the distributional product, $B_j$ has order at most $L$ by applying $D_j$ to $\int w(y)\psi(vy)dy$. Test $\beta^K B_j$ against $\chi(\beta/\eta)\psi(\beta)$ with $\chi$ smooth, compact and one near zero. The result is $O(\eta^{K-L})$, which tends to zero. The same cutoff applied to the extended density tends to zero. Their difference is supported at zero and therefore equals its cutoff for every $\eta>0$, proving equality. This rules out any hidden point-supported terms.

## 4. Matching the shift in moment number

Increase $K$ if necessary so that (4) holds at every odd $k>K$. With $b_j^*(\beta)$ the ordinary density of $\beta^K B_j$, set
$$
 F(\beta,\alpha)=\sum_j b_j^*(\beta)\,u_j^{(K)}(\alpha). \tag{5}
$$
It has the required support, regularity and parities. Since $K>0$, $\int F(\beta,\alpha)\,d\alpha=0$ at every $\beta$. At least one $b_j^*$ is nonzero because some cofactor has nonzero moments at arbitrarily high odd degrees and $w_k>0$ there. No nonzero compact bump can have identically zero $K$th derivative. Disjoint supports in $\alpha$ prevent cancellation of this column.

For small $t$, differentiate (2) under the integral and integrate by parts $K$ times in $\alpha$. The coefficient of $t^k$ is
$$
 \frac{(-1)^K(k+K)!}{k!}\, w_{k+K}
       \sum_j M_{ij}(k+K)d_j(k+K). \tag{6}
$$
Odd $k$ give zero by (4), even $k$ by oddness of $w$. The common shift is essential. Multiplying the $\beta$ densities by a power without compensating it on the $\alpha$ side would use mismatched moment numbers. The construction has annihilated the entire analytic germ, including all subtraction terms.

## 5. Physical values and nontriviality

For $\mathrm{Im}\,t>0$ the argument $\alpha+t\beta$ either avoids the real axis or, when $\beta=0$, stays inside the analytic interval. On compact subsets the integral is holomorphic. The identity theorem applied from the small disk gives zero everywhere in the upper half-plane. For real $t_0>1$ take the boundary value $t=t_0+i0$. A positive cut can only occur for $\beta>0$ and a negative cut only for $\beta<0$. These are exactly the prescriptions for $\xi\to\xi-i0$. This limit is pointwise after integration for each $t_0$. Near $\beta=0$ analyticity is uniform. Elsewhere the smooth $\alpha$ tests are translates of fixed compact bumps, in a bounded test-function family, and the two boundary distributions are approached from their respective sides. Distributional convergence is uniform on this compact family of translates, so one can integrate against the continuous $\beta$ densities. Equivalently one can first convolve each boundary distribution with its bump. Thus both parts of each physical CFF vanish at every skewness in the question.

The input GPD is
$$
 H_F(x,\xi)=\int F(x-\xi\alpha,\alpha)\,d\alpha.
$$
It is odd in $x$, even in $\xi$, has the prescribed support, and its $k$th $x$ moment is a polynomial of degree at most $k$ by expansion of $(\beta+\xi\alpha)^k$. There is no independent D-term. Were $H_F$ identically zero for all $0<\xi<1$, the Fourier transform of compactly supported $F$ would vanish at every $(s,\xi s)$ for real $s$, hence on a real open wedge. Real analyticity and Fourier uniqueness would force $F=0$. This proves the deformation is genuine.

Finally one may place each new family of $\alpha$ bumps in another disjoint symmetric pair of intervals inside $(-a,a)$. The construction gives arbitrarily many linearly independent shadows by support separation and injectivity of the full Radon data. The [factorization argument](factorization.md) below the level of the CFF shows why the same inputs work for a whole interval of scales.

# A 0.97 two-cube criterion and a relative Peter–Weyl estimate for Wilson SU(2)

**Partial result for [YM-R11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-R11).** The physical input for the criterion at $b=10$ is open. All statements concern the lattice at fixed spacing.

## 1. A conditional theorem

Use normalized Haar measure on every positive link of a periodic rectangular four-dimensional lattice. The pure isotropic plaquette factor is $k(g)=\exp(10\chi(g))$ with $\chi=\operatorname{Tr}_{\mathbf 2}$ real. Thus $b=10$ and $\beta_W=20$. Each unoriented plaquette is counted once. Write $Z(x)$ for the partition function at the four integer lengths $x$, and $Z_N=Z(N,N,N,N)$.

**Theorem.** If for some positive multiple $N$ of eight
$$
 Q_N=\frac{Z_{2N}}{Z_N^{16}}\ \ge\ 0.97 ,
 \tag{1}
$$
then the physical symmetric one-step transfer on every cubic spatial torus of integer side $L\ge N$ satisfies
$$
 \lambda_1(L)/\lambda_0(L) \le \exp[-5/(256N)] .
 \tag{2}
$$
Eigenvalues are ordered starting from zero and counted with multiplicity. A single relative gap for all sizes, conditional on (1), is at least
$$
 \min\{1-e^{-5/(256N)},e^{-120(N-1)^3}\}.
$$
Section 2 controls discarded representations and all mixed blocks. Section 5 gives a sufficient rational test for (1) in two finite matrices. Section 6 tests direct estimates at the target coupling.

The input ratio comes from [Grover](https://arxiv.org/abs/2611.07400) and [rStation paper 4, §§3–6, Claude operated by Juan Ospina](https://rstation.ai/problems/yang_mills/papers/4). For $D=4$ Proposition 4.7 there guarantees its scalar iteration at defect $1-Q_N\le1/69$ and reports failure at $1-Q_N\ge1/68$. Here the same input allows defect $3/100$ on the specified size grid. We keep the cost accumulated at intermediate integer lengths inside one doubling. The comparison is between sufficient tests. It does not assert that every gap estimate is stronger or that the physical input holds. [rStation paper 2](https://rstation.ai/problems/yang_mills/papers/2) treats quantitative purity at much smaller Wilson coupling.

## 2. Physical transfer and finite relative control

On a slice with $E$ links and $P$ spatial plaquettes use the gauge-invariant subspace of product Haar $L^2$. Let $K$ be convolution with the product of $k$ on the links, $W$ multiplication by the product over spatial plaquettes, and $T=W^{1/2}KW^{1/2}$. Both factors commute with site gauge averaging. In a periodic trace this averaging integrates exactly the timelike links, and the two half-weights give the spatial weights. Thus the partition function in any direction of length $j$ is the trace of the $j$th power on the physical subspace. The central kernel has nonnegative character coefficients by expansion of the exponential in tensor powers. The convergence weighted by dimensions follows by evaluation at the identity. This gives positive trace-class transfer operators. The strictly positive continuous kernel on the compact configuration space gives a positive simple top eigenfunction by positivity improvement. It is invariant by uniqueness. Equivalently, a maximizing eigenfunction may be replaced by its modulus, equality forces constant phase, and a strictly positive eigenfunction precludes a second orthogonal maximizing eigenfunction.

Write $S_n(t)=\sum_{j=0}^n t^j/j!$. Replace each factor by
$$
 k_n(g)=e^{-20}S_n(20+10\chi(g)),\quad a=e^{-40}S_n(40),\quad \delta=1-a^{E+P}.
$$
Use subscripts $n$ for the corresponding factors. Let $\mu_i$ be the eigenvalues of the physical finite Gram matrix $B_n=K_n^{1/2} W_n K_n^{1/2}$ on the tensor product with link spins through $n/2$, padded with zeros. Then
$$
 0\le\lambda_i-\mu_i\le\delta\lambda_0,\qquad
 (1-\delta)\mu_1/\mu_0\le\lambda_1/\lambda_0\le\mu_1/\mu_0+\delta .
 \tag{3}
$$
In fact $ak\le k_n\le k$ pointwise, by the monotonicity of $1-e^{-t}S_n(t)$ for $0\le t\le40$. Separately, $0\preceq K_n\preceq K$ in operator order, because each power of $20+10\chi$ has nonnegative character coefficients, as does the omitted tail. The spin support follows from tensor products. These two orders play different roles.

For $U_n=W^{1/2}K_n W^{1/2}$ the kernel inequality gives
$$
 |\langle f,(T-U_n)g\rangle|
 \le(1-a^E)\langle |f|,T|g|\rangle
 \le(1-a^E)\lambda_0\|f\|\|g\|.
$$
Moduli remain gauge invariant. The bound covers all mixed blocks, with no hypothesis aligning the two vacuum vectors. Min–max and the operator order control every eigenvalue. Swap the two factors in the positive Gram construction of $U_n$, preserving nonzero eigenvalues with multiplicities. Now $a^P W\le W_n\le W$ gives
$$
 \lambda_i\ge\mu_i\ge a^P(\lambda_i-(1-a^E)\lambda_0)\ge\lambda_i-\delta\lambda_0 .
$$
This proves (3). The top scale obeys $\lambda_0\ge\mu_0>0$ and also $\lambda_0\ge e^{-20(E+P)}$ by the constant trial state. A better bound is given below.

If $n+2>40$, a geometric majorant gives
$$
 \delta\le (E+P)R_n,\qquad R_n=\frac{40^{n+1}}{(n+1)!\,S_n(40)}\frac{n+2}{n+2-40}.
$$
For fixed accuracy, $n=O(\log E/\log\log E)$ suffices on cubes. This order is necessary for this particular scheme to retain a fixed positive fraction of the vacuum eigenvalue. Indeed $k_n\le e^{-20}S_n(20) k$ in **character coefficient order** by expanding the binomial, so $\mu_0/\lambda_0\le(e^{-20}S_n(20))^E$. The first omitted term and Stirling's estimate give the converse order. This is not a lower bound on the cost of approximating only the gap ratio.

## 3. Directional estimate with all excitations

The free-energy density $F(x)=\log Z(x)/\prod x_i$ is nonincreasing in each side by monotonicity of sequence norms. With transverse sides fixed, at a reference length $n$ put $r_i=(\lambda_i/\lambda_0)^n$ for $i\ge1$, $R=\sum_{i\ge1}r_i$, $S(t)=\sum_{i\ge1}r_i^t$. Suppose
$$
 \ell=\log(1+R)-\tfrac12\log(1+S(2))\le d<1/7.
$$
Then $R\le u(d)=(1-\sqrt{1-4d})/2<1/5$. In fact $S(2)\le R$ gives $R\le e^{2d}-1\le2d/(1-2d)<1/2$. Now $S(2)\le R^2$ gives $\ell\ge\log(1+R)-\tfrac12\log(1+R^2)\ge R-R^2$. The derivative of the difference in this last inequality is $R^2/(1+R)+R^3/(1+R^2)$. This selects the small inverse root.

For $2\le t<w$ define $H_{t,w}(r)=r^t/t-r^w/w$. We use
$$
 \frac{\log(1+S(t))}t-\frac{\log(1+S(w))}w
 \le \frac{S(t)}t-\frac{S(w)}w \le H_{t,w}(u(d)).
 \tag{4}
$$
The first inequality uses monotonicity of $x-\log(1+x)$ and the ordering of the denominators. For the second, $H(r)/r$ is increasing on $(0,1/5]$. Its derivative has the sign of $(t-1)/t-r^{w-t}(w-1)/w$, positive since $(\log((s-1)/s))'\le1/2$ for $s\ge2$ and $-\log r\ge\log 5$. Hence $\sum_i H(r_i)\le H(R)\le H(u(d))$, with zero terms by continuity.

## 4. Enlarging rectangles

Use $n^4$ as shorthand for a four-tuple when it is an argument of $F$. Set $A_n=-\log Q_n=(2n)^4(F(n^4)-F((2n)^4))$. Start with $A_n\le A$. Move from $(2n)^4$ to $(4n)^4$ by increasing each side in turn from $tn$ to $wn$ for $t=2,2+1/8,\ldots,4-1/8$ and $w=t+1/8$. All sides are integral. For each $t$, after $i=0,1,2,3$ sides have changed, write $v=w^i t^{3-i}$. The transverse volume for the active side is $n^3v$.

Keep an upper bound $h$ on $(2n)^4(F((2n)^4)-F(x))$ at the current rectangle, starting at zero. Monotonicity and the trace identity give
$$
 \ell=n^4v(F(n,\perp)-F(2n,\perp))
 \le n^4v(F(n^4)-F(x))\le d=v(A+h)/16.
$$
Provided $d<1/7$, (4) gives the valid update
$$
 h\ \leftarrow\ h+(16/v)H_{t,w}(u(d)).
 \tag{5}
$$
Indeed the top eigenvalue cancels in the difference of densities. After the 64 changes $A_{2n}\le16h$.

Condition (1) implies $A_N\le61/2000$ by $-\log(1-z)\le z+z^2/(2(1-z))$ at $z=0.03$. [steps.py](steps.py) checks eight complete transitions with rational directed rounding. In (5) it bounds the square root down, then rounds the eighth root of the upper argument up, using integer powers. The same argument is used in both terms of $H$, valid by monotonicity. The upper bounds on $A_{2^jN}$ for $j=1,\ldots,8$ are, rounded up,
$$
 0.030073,\ 0.029051,\ 0.026706,\ 0.021818,\ 0.013603,\ 0.004727,\ 0.000500,\ 0.000005 .
$$
For $A\le1/2048$ use just $t=2,w=4$. As long as $h\le A$, we have $v=8\cdot2^i$, $d\le8A$, $u(d)\le2d$. Each increment is at most $2^i(A+h)^2$, so induction gives $h\le60A^2\le A$ at every stage. Thus $A_{2n}\le960A^2$. Since $960/200000<e^{-5}$, for $j\ge8$ we have $A_{2^jN}\le e^{-5\cdot2^{j-8}}/960$.

For any integer $L\ge N$, take $n=2^jN\le L\le2n$. On the slice with three sides $L$ we have
$$
 \ell\le nL^3(F(n^4)-F((2n)^4))\le A_n/2 .
$$
Thus $(\lambda_1/\lambda_0)^n\le R\le A_n$. For $j<8$ use $61/2000< e^{-5/2}$. For $j\ge8$ use the iterated bound. Taking the $n$th root gives (2) including odd $L$.

For a smaller slice put $M_W=\sqrt W$ and let $\Omega$ be the positive vacuum. The Markov transform has rows proportional to $K(X,Y)M_W(Y)\Omega(Y)$ on invariant observables. Since $e^{-20E}\le K(X,Y)\le e^{20E}$, each row dominates the same probability density proportional to $M_W\Omega$ times $e^{-40E}$. The oscillation of any real function contracts by a factor at most $1-e^{-40E}$. Apply this to the continuous eigenfunction divided by $\Omega$ for each positive subleading eigenvalue. This proves the small-volume part and also covers a side of one.


## 5. Finite arithmetic input and control

Let $I_j(L)$ be the integral on the four-dimensional periodic cube of the product of $S_j(20+10\chi(U_p))$ over the $6L^4$ faces. Then
$$
 I_j(L)=e^{120 L^4}\operatorname{Tr}(B_j(L)^L).
$$
This is rational. In unit quaternion coordinates all integrands defining $I_j$ are polynomials over the rationals. The normalized $S^3$ moment with a component of odd degree is zero and that with powers $2m_i$ is $\prod_i(1/2)_{m_i}/(2)_{\sum_i m_i}$ with rising factorials. One can also work on the finite range of $K_j$ with the similar product $K_jW_j$, removing the known scalar normalization. The kernel monomials, their Haar Gram matrices and site averaging use those same rational moments.

With $a=e^{-40}S_j(40)$ and $\widehat Q=I_j(2N)/I_j(N)^{16}$ the common normalizations cancel, giving
$$
 a^{96N^4}\widehat Q\le Q_N\le a^{-96N^4}\widehat Q.
$$
Choose $96N^4 R_j\le10^{-4}$ as in §2. Then a sufficient finite test for (1) is
$$
 9999 I_j(2N)\ge9700 I_j(N)^{16}.
 \tag{6}
$$
For $N=8$, $j=85$ suffices for the error allowance only. The integrals in (6) have not been evaluated.

As a separation check between scalar tests, take $Z(x)=1+\exp(-c\prod_i x_i)$ with $\exp(-cN^4)=1/600$. Every direction has a positive two-level transfer for fixed transverse sides. The exact ratio $(1+600^{-16})/(1+1/600)^{16}$ lies strictly between $97/100$ and $67/68$. It passes (1) and fails the earlier scalar recursion of Proposition 4.7. This example is only a positive-transfer system, independent of the physical $SU(2)$ action.

## 6. Direct bound at the target coupling and its limitation

On a slice without self-loops let $V$ count vertices, $E=3V$ and $m=E-V+1$. The Haar constant is
$$
 z=\int k=\sum_{i\ge0}100^i/[i!(i+1)!],
$$
by the quaternion moments. [physical.py](physical.py) bounds $e^{15}<z<e^{16}$ and $114<e^{20}/z<115$ using geometric tails. Let $K_g$ denote the site-averaged convolution kernel. Then $1\le K_g(X,Y)\le e^{20m}z^{V-1}$. For the lower bound the exponent has zero average over the gauge at either end of each link, so Jensen applies to the sum. For the upper bound take the pointwise maximum on links outside a spanning tree and integrate the remaining links from the leaves. This improves the minorization constant on this fixed slice to $e^{-20m}z^{1-V}$.

The physical constant vector has convolution eigenvalue $z^E$ and the remaining spectrum is nonnegative. Hence $\lambda_0\ge z^E\int W$. The diagonal bound gives $\operatorname{Tr}T\le e^{20m}z^{V-1}\int W$. Using $\operatorname{Tr}T^N/\lambda_0^N\le\operatorname{Tr}T/\lambda_0$ gives $\ell\le m(20-\log z)$. A single sequence of four doublings from $N$ to $2N$ then gives
$$
 A_N\le (20-\log z)\sum_{i=0}^3 2^{4-i}(2\cdot2^iN^3+1)<5(128N^3+30).
$$
At $N=8$ the latter ceiling is 327830, far above $-\log(0.97)$. This direct trace bound loses the suppression of excitations in the $N$th power. It neither proves nor refutes (1). A physical application still needs a lower bound for the ratio itself at one admissible scale. A continuum mass gap would require additional work even after a fixed-spacing result.


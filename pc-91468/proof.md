# A power saving and an exact constant in the explicit part of the empty-diamond determinant

Denis Titov · PC-91468 · partial result

I use the [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/14289) and [Zhang and Cui's accompanying proof](https://github.com/DelicateNorman/empty-diamond-fermi-sea/blob/63b2a0c0e868cece53b5f5cf7bd2438eaa2bf0c9/proof.pdf), denoted ZC. The notation $N=2n+1$, $v=\log 2$, $Z=\zeta'(-1)$ and $R_n$ is theirs. Write
$$
 B_N=(v-1)N^3/3-(N/3)\log N+(1/2+v/6+4Z)N,\qquad R_n=\log P_n-B_N.
$$

**Result.** For some absolute $C$,
$$
 R_n=O\big(N^{13/15}(1+\log N)^C\big).
$$
More precisely, if $C_n$ is the sum of the four mixed terms defined below, then
$$
 R_n=C_n+\frac12\zeta'(-2)-\frac34\log 2+\frac1{240N}+O(N^{-3}).
 \tag{1}
$$
Thus convergence is equivalent to convergence of $C_n$. The value $-0.535084613949\ldots$ would follow if $C_n\to0$. Section 6 proves cancellation through constant order for one moving regularization, with the other logarithm fully singular. I do not prove either boundedness or convergence of $C_n$.

ZC prove $R_n=o(N)$. Their triangular reduction, univariate products, Laurent symbols and convex separation are important here. I quantify the convergence by estimating a logarithm **after** compression, using positive finite windows even when their two coordinate matrices cease to commute. I also evaluate the full constant and the first inverse power of the explicit products. Both steps are needed to distinguish what the numerical candidate measures.

## 1. Determinants and the exact split

Put $a=\sigma-1/2,\ b=\eta-1/2,\ m=n-\sigma-\eta$ for $\sigma,\eta\in\{0,1\}$. On $x,y\ge0,\ x+y\le1$, let $L(c,d)$ be the log Gram determinant for monomials of total degree at most $m$ with density $x^a y^b(1-x)^c(1-y)^d$. All these letters depend on the block. Define
$$
 C_n=\sum_{\sigma,\eta}\{L(a,b)-L(a,0)-L(0,b)+L(0,0)\}.
$$
Let $D_k(p,q)$ be the log Gram determinant of $1,x,\ldots,x^k$ for $x^p(1-x)^q$ on the unit interval. Set
$$
 T_m(a,b;c)=\sum_{j=0}^m\{D_j(b,0)+D_{m-j}(a,2j+1+b+c)\},
\quad S_m=\sum_{j=0}^m[D_j(a,a)+D_j(b,b)].
$$
Then
$$
 \log P_n=C_n+A_n,\qquad
 A_n=\sum_{\sigma,\eta}[T_m(a,b;a)+T_m(b,a;b)-T_m(a,b;0)-S_m].
 \tag{2}
$$
Indeed shifting both momenta by $\pi$ exchanges filled and empty regions up to edges. Even and odd reflection in each variable give the cosine and sine bases, with $x=\sin^2(p/2),y=\sin^2(q/2)$. The diamond in momenta is the triangle, the full square supplies the normalizing Gram determinant, and each sine factor lowers the degree by one. For $L(c,0)$ separate $t=y/(1-x)$ and then $x$, as in ZC (2)–(4). In the square the tensor basis gives $S_m$. We use $n\ge2$ throughout the asymptotic proof.

## 2. Evaluating the explicit products

Write $g(u)=\log G(1+u)$ for Barnes' function. Multiplying the monic shifted Jacobi norms gives
$$
 D_k(p,q)=g(k+1)+g(k+p+1)+g(k+q+1)+g(k+p+q+1)
 -g(p)-g(q)-g(2k+p+q+2).
 \tag{3}
$$
Use the beta integral at removable singularities. To keep the small endpoints exact, form $S(z)$ by replacing each $g(u)$ in $A_n$ by $z^{2u}$. We have $S(1)=S'(1)=0$ and $S(-1)=0$. Indeed each $D_k$ gives 1 and $4(k+1)$ at 1 for the value and derivative respectively, which cancel in (2). At $-1$ the value for $D_k$ is 1 as well. For $z=e^{-w/2}$ define
$$
 K(z)=\frac{z^2 S(z)}{(1-z^2)^2},\qquad
 {\cal M}(s)=\frac1{\Gamma(s)}\int_0^\infty K(e^{-w/2})w^{s-1}\,dw.
$$
Then $A_n=-{\cal M}'(0)$ by continuation. In fact the contribution from $z^{2u}$ is $\zeta(s-1,u+1)-u\zeta(s,u+1)$ for $\Re s>2$. Its negative derivative at zero differs from $g(u)$ by a linear term $-u\log(2\pi)/2$ and a period-one function. This follows just by incrementing $u$ and using $\zeta'(0,x)=\log\Gamma(x)-\log(2\pi)/2$. The three identities for $S$ cancel these discrepancies on the integer and half-integer grids.

Write $K=K_0+z^N K_1+z^{2N}K_2$. The following rational functions give the identity:
$$
\begin{split}
 K_0={}&-\frac{3N}{2(z+1)^2}+\frac{N+3}{2(z-1)^2}
 +\frac{3(2N-1)}{4(z+1)}+\frac{2N+3}{4(z-1)}
 +\frac1{z^2+1}+\frac1{(z-1)^3},\\
 K_1={}&-\frac{z(z+1)}{(z-1)^3},\\
 z^2 K_2={}&4n+7+(n+1)(z^2-4z)
 -\frac{n-3}{(z-1)^2}+\frac{3(2n+1)}{2(z+1)^2}\\
 &-\frac{9(4n+3)}{4(z+1)}-\frac{12n-11}{4(z-1)}
 -\frac1{z^2+1}+\frac1{(z-1)^3}.
\end{split}
$$
One way to check the algebra is to replace $D_k$ by
$z^{2k+2}(1+z^{2p})(1+z^{2q})-z^{2p}-z^{2q}-z^{4k+2p+2q+4}$
and sum the geometric series in $j$. The accompanying check verifies this as a polynomial identity with formal $z^{2n}$ and $n$.

The constant coefficient of $K_0$ at $z=0$ is zero. The coefficient of $z^j$ for $j\ge1$ is
$$
 -j^2/2+Nj/2-1/4+(-1)^j(-3Nj/2-3/4)+\cos(\pi j/2).
$$
Thus its Mellin transform is
$$
 -2^{s-1}\zeta(s-2)+N(2^{s+1}-6)\zeta(s-1)
 +[2^{s-1}-3/2-1+2^{1-s}]\zeta(s).
$$
Its negative derivative gives $\zeta'(-2)/2-3v/4+4NZ+Nv/6$. For the shifted terms expand at zero in $w$:
$$
 K_1=16w^{-3}-w/240+O(w^3),\qquad
 K_2=-8w^{-3}-2Nw^{-2}+1/(2w)+N/6-3w/160+11Nw^2/480
 +O(w^3+Nw^4).
$$
The indicated parity of the $N$ coefficient follows also by $z\mapsto1/z$. Apply
$w^k e^{-\beta w}\mapsto\Gamma(s+k)\beta^{-s-k}/\Gamma(s)$ with $\beta=N/2,N$ respectively. The two negative derivatives together are
$(v-1)N^3/3+N(1/2-(\log N)/3)+1/(240N)+O(N^{-3})$.
For the error use $1/\Gamma(s)=s+O(s^2)$ and integrate the displayed remainders divided by $w$ up to one. The rest is exponentially small. This proves (1).
## 3. A quantitative edge calculation

The rest bounds $C_n$. All implicit constants are uniform for the four choices of $a,b$. Write $A\lesssim_* B$ for $|A|\le C_0(1+\log m)^{C_1}B$. Put
$$
 \delta=m^{-4/15},\quad r=1-\delta,\quad F=\log(1-x),\quad G=\log(1-y),
 \quad f=\log(1-rx),\quad g_1=\log(1-ry).
$$
In this calculation $g_1$ denotes the regularized second logarithm. Use the ensemble of size $\binom{m+2}2$ on the triangle with squared monomial determinant times the product of the single-point weights for $L(c,0)$, $|c|\le1$. Let $P$ project onto the degree cutoff in this weighted space, $Q=1-P$ and $[U]$ denote the sum of $U$ over the points. For the centered log moment $\Phi_c$ and covariance $B_c$, Gram expansion gives
$$
 \Phi_c(U)=\operatorname{Tr}_{P}\{\log(Pe^U P)-PUP\},\qquad
 B_c(U,V)=\operatorname{Tr}P U Q V P .
 \tag{4}
$$
Logs of compressions act on their range. For singular logs use the integrable moments in the interior of the weight domain.

Here is our finite-scale version of ZC (9)–(12). In degree coordinates $(d,j)=(k+j,j)$ the orthonormal basis is
$$
 p_k^{a,B_j}(x)(1-x)^j p_j^{b,0}(y/(1-x)),\qquad B_j=2j+1+b+c,
$$
where $p^{p,q}$ are shifted Jacobi polynomials of unit norm for $x^p(1-x)^q$ with positive top coefficient. To freeze a point of the degree edge use $\rho=j/m$, $u=(1+\rho)/2,\ t=(1-\rho)/2$ and the full two-dimensional Laurent matrices with symbols
$$
 X=ut(2+z+z^{-1}),\qquad
 Y=(1-X)/2+\{wz(u-tz^{-1})^2+w^{-1}z^{-1}(u-tz)^2\}/4.
$$
The variables $z,w$ record shifts of $d,j$ respectively. These functions are in $[0,1]$ and $X+Y\le1$. Define the real bilinear form by polarizing
$$
 V(U,U)=\int_0^1\int_{\mathbb T}\sum_{h\ge1} h\,|[z^h]U(X,Y)|^2\,d\omega(w)\,d\rho
$$
with normalized angular measure. Then for $U=\alpha f+\beta g_1$, $|\alpha|,|\beta|\le 1/2+1/\log m$,
$$
 \Phi_c(U)=m V(U,U)/2+O_*(m^{13/15}),\qquad
 B_c(f,U)=m V(f,U)+O_*(m^{13/15}).
 \tag{5}
$$
In the second assertion the same bound works for either coordinate on the left.

**Finite propagation.** Both coordinate matrices have band one in the max metric, by the construction in ZC §3. More explicitly the two connections raising $B$ to $B+1$ have coefficients
$$
 \sqrt{\frac{(k+B+1)(k+a+B+1)}{(2k+a+B+1)(2k+a+B+2)}},
 \quad -\sqrt{\frac{k(k+a)}{(2k+a+B)(2k+a+B+1)}}.
$$
The first multiplies the new polynomial of degree $k$, the second that of degree $k-1$. This follows from the leading terms and orthogonality, with zero-degree exceptions interpreted by continuity. Their Gram product gives $1-x$. For $y$ use the $j$ recurrence of the other factor and two such connections for the raising term, with the transpose for lowering. In a box of radius $3R$ around $(m,j)$, $R=o(m)$ and $5R<j<m-5R$, the coordinate entries differ from the frozen ones by
$$
 O(R/m+1/j).
 \tag{6}
$$
Indeed each square root differs from $u$ or $t$ in magnitude by $O((R+1)/m)$ by bounding the geometric means by their two factors. The fixed-exponent recurrence in $j$ differs from $(1/4,1/2,1/4)$ by $O(1/j)$. This proves (6) also in operator norm for the restricted matrices by the finite band.

**Localization of the trace density.** Choose $R=\lceil C_2\delta^{-1}\log^2 m\rceil$ with sufficiently large absolute $C_2$. The diagonal entries in (4) for (5) are determined up to $O(m^{-12})$ by cutting both coordinates to a box of radius $R$ about that entry and using the inherited projection. On the box write $A=1-rx,\ B=1-ry$. Compute the positive matrix as
$$
 E=A^{\alpha/2}B^\beta A^{\alpha/2}.
$$
On the uncut space it is exactly $e^U$. In either case its spectrum is in $[l,h]$ with $l=\delta^{\alpha_++\beta_+},\ h=\delta^{-\alpha_- -\beta_-}$, where the subscripts are the positive and negative parts in magnitude. Hence $h/l=O(\delta^{-1})$.

For details, on $[b,1]$ approximate $\log x$ and each required power by degree $C b^{-1/2}\log m$ to error $m^{-40}$ when $b\gtrsim\delta$. Indeed an affine Bernstein ellipse of parameter $1+c_0\sqrt b$ lies in $\Re z>b/2$ for small $c_0$, and the Chebyshev tail bound follows by summing the geometric series of Laurent coefficients there. The suprema are polynomial in $m$. Apply this first to the factors of $E$, then to the compressed logarithm after dividing by $2h$ and using $b=l/(4h)$. The perturbed positive matrix remains in this larger interval. Log error due to the inner approximations is $O(m^{-30})$ by the resolvent integral for the logarithm. The product of the degrees, including the three inner factors, fits the chosen radius. For the covariance only the inner logarithms are needed. These estimates explain why cutting the box causes no commutation assumption. At depth greater than $R$ from the cut the uncut diagonal error from zero is $O(m^{-12})$, by comparing with projection equal to the identity throughout the propagation region.

**Stability of the cut calculation.** If the two coordinate pairs on the box differ by at most $\epsilon$ in norm, their log densities in (4) differ by $O_*(\delta^{-5/4}\epsilon)$. To see this let $S_i=B_i^{\beta/2} A_i^{\alpha/2}$. For $0\le p\le1$,
$\|A_1^p-A_2^p\|\le p\delta^{p-1}\epsilon$
by the integral for fractional powers (integrate the resolvent difference), including the elementary endpoints. Thus
$\|A_1^p A_2^{-p}-1\|\le\epsilon/\delta$ for either sign of $p$, $|p|\le1$, using $A_1^{-|p|}(A_2^{|p|}-A_1^{|p|})$ for negative powers. The same holds for $B$. Consequently
$$
 \|S_1S_2^{-1}-1\|\le (1+\delta^{-|\beta|/2})\epsilon/\delta.
$$
The reverse comparison holds too. Taking squared norms and compressing gives two-sided multiplicative order bounds for $P E_iP$. Operator monotonicity of the logarithm now gives the asserted estimate since $\delta^{-1/(2\log m)}=O(1)$. For $PUP$ and the covariance the ordinary resolvent Lipschitz bound $1/\delta$ for the constituent logarithms suffices, with at most another log factor.

There are $O(R^2)$ discarded end sites within $R$ of the cut, each costing $O_*(1)$. On the other sites (6) and stability cost in total
$$
 O_*\left(\delta^{-5/4}R\sum_{5R<j<m-5R}(R/m+1/j)\right)
 =O_*(\delta^{-5/4}R^2).
$$
Replacing the sum by integration in $\rho$ costs at most the same, by the Lipschitz dependence of the frozen coordinates and the same box argument, with $O(R^2)$ end cost. In these comparisons choose the boxes for each depth separately. Their centers lie within $R$ of $d=m$.

**The frozen trace.** Fourier transform in $j$ and sum the diagonal over the kept half-line in $d$. The tail omitted at depths beyond $R$ is negligible also in this infinite sum. Indeed at depth $b'>R$ repeat localization with tolerance $(mb')^{-20}$ and radius $C\delta^{-1}\log^2(mb')< b'$ by enlarging $C_2$. For covariance the sum is the Fourier crossing count in $V$. For the log density the sum is half the quadratic form. Here are details to fix the factor. Reflect the kept half-line onto nonnegative indices. For the real scalar symbol $U$ at fixed $\rho,w$, let $A_-$ be the strict upper part and $A_+$ the lower part including the diagonal of its Toeplitz compression. One-sided multiplication gives
$T(e^{sU})=e^{sA_-} e^{sA_+}$. All coefficients decay exponentially at fixed $m$. Thus $[A_-,A_+]$ is trace class with trace $\sum_{h\ge1}h|U_h|^2$ by the shift calculation. If $D=A_-+A_+$ and $M=T(e^{sU})$, then $M-e^{sD}$ is differentiably trace class by differentiating the product and integrating the commutator. The trace derivative of $\log M-sD$ is
$\operatorname{Tr}(M^{-1}M'-D)$.
For clarity, differentiate the difference of the log resolvent integrals, subtracting the one for $e^{sD}$ before cycling the trace. Every difference has a trace-class factor and the resolvents give integrable decay. Equivalently apply this to $\log M-\log(e^{sD})$ by interpolating along the positive segment between the two and differentiating the resulting trace integral. Now
$M^{-1}M'-D=e^{-sA_+}A_- e^{sA_+}-A_-$
has trace $s\operatorname{Tr}[A_-,A_+]$. Integrate from zero to one. This is the scalar Laurent calculation underlying ZC §4 and the right-limit method of [Breuer and Duits](https://arxiv.org/abs/1309.6224). Since $\delta^{-5/4}R^2\lesssim_*m^{13/15}$ this proves (5).
## 4. Paying for the hard endpoint only where it is visible

We need two estimates in the ensemble with the single extra weight $(1-x)^c$, $|c|\le1$:
$$
 B_c(F,F)=m V(f,f)+O_*(m^{13/15}),\qquad
 B_c(F,U)=m V(f,U)+O_*(m^{13/15}).
 \tag{7}
$$
Here $U$ is as in (5). The estimates with $x,y$ interchanged hold after also interchanging $a,b$. The quadratic forms for the two orders agree. For example take the untilted covariance limit in the two bases for fixed polynomials, and then approximate the fixed regularized logarithms for any fixed $r<1$ in $C^1$ by their Taylor series. In the circle energy norm this is valid by the uniform first derivative bound of the symbols and Parseval.

To see the first estimate directly, the $j$ block of $B_c(F,F)$ is $\partial_{B_j}^2D_{m-j}(a,B_j)$. For $j\ge1$ it is
$$
 \log\frac{(1+j/m)^2}{4(j/m)}+O(1/j).
$$
This follows from (3) and $(\log G(1+x))''=\log x+O(1/x)$ for $x\ge1$, by the sectorial [Barnes expansion](https://dlmf.nist.gov/5.17) or by summing trigammas. The $j=0$ block is $O(1+\log m)$ since $B_0\ge-1/2$. An integral comparison gives an $O(\log m)$ total error relative to the integral times $m$. For $f$, the positive Fourier coefficients at each $\rho$ are $-q^k/k$ with
$$
 q=\frac{1-\sqrt{\delta+(1-\delta)\rho^2}}{1+\sqrt{\delta+(1-\delta)\rho^2}},
$$
by factoring $1-rX$. Thus its energy density is $\log((1+s)^2/(4s))$ at $s=\sqrt{\delta+(1-\delta)\rho^2}$. The change from $s=\rho$ integrates to $O(\sqrt{\delta})$ since it is bounded by $\frac12\log(1+\delta/\rho^2)$ in absolute value. This yields the first estimate and shows $V(f,f)$ stays bounded.

For the second estimate isolate $F-f$ on the crossing from $P$ to $Q$. For $j\ge1$ let $J$ denote the Jacobi matrix for $x$ in this block, and $P_j$ the cutoff at $m-j$. With $Q_j=1-P_j$ the matrix
$Q_j(1-tJ)^{-1}P_j$ has rank at most one for $0<t<1$, by the block equations and the tridiagonal form. Its trace norm is therefore bounded by
$$
 \min\{(1-t)^{-1},C(m/j)^2\}.
 \tag{8}
$$
Here is a proof of the second bound. For a degree $k\le m-j$ polynomial $p$ of unit norm with weight $W=x^a(1-x)^B$, write $I=\int x|p|^2 W/(1-x)$. Integrating the derivative of $x W|p|^2$ gives, for $B>0$,
$$
 BI\le a+1+2\sqrt I\,\sqrt{k(k+a+B+1)}.
$$
We used the Jacobi derivative bound $\int x(1-x)|p'|^2W\le k(k+a+B+1)$, obtained by diagonalizing the polynomial Sturm–Liouville operator or by integration by parts in its eigenbasis. Apply the inequality successively with $B=B_j$ and $B=B_j-1$ (renormalizing), both at least $j/2$. This gives $\|p/(1-x)\|_W\le C(m/j)^2$, as required.

Now $F-f=-\int_r^1 x/(1-tx)\,dt$. For the crossing replace $x/(1-tx)$ by $(1-tx)^{-1}/t$ and use (8). The sum of its integrated bounds is $O(m\sqrt\delta)$ up to logarithms: use $O(1+\log m)$ for $j\le m\sqrt\delta$ and $O(\delta m^2/j^2)$ thereafter. Pair with $U$ in operator norm. For the remaining $j=0$ block use Cauchy–Schwarz. Its $F$ crossing has squared Hilbert–Schmidt norm $O(1+\log m)$ as above. Its $f$ crossing is bounded by the same quantity since the tridiagonal $J$ has nonnegative entries, and the series for $-f$ increases entrywise to that of $-F$. The crossing for $U$ on the whole space has Hilbert–Schmidt norm $O_*(\sqrt m)$ by (5) and the first estimate with coordinate exchange. This proves (7) since $m\sqrt\delta=m^{13/15}$.

## 5. Recombination without a fixed-degree approximation error

Write $\Phi=\Phi_0$. Integrate (7) twice for the single tilt, and once for the shift of the mean of $U$. Adding (5) in the tilted ensemble yields
$$
 \Phi(cF+U)=\tfrac m2 V(cf+U,cf+U)+O_*(m^{13/15}).
 \tag{9}
$$
The pure singular variable may be either one. Crucially the regularized test may depend on $m$.

Let $H=aF+bG$, $W=af+bg_1$. Convexity gives an upper bound for $\Phi(H)$ by the average of (9) at
$2aF-af+bg_1$ and $2bG+af-bg_1$. Both regularizations are $W$. For the reverse inequality put $\epsilon=1/\log m$ and $H_*=(1+\epsilon)W-\epsilon H$. Apply the same upper bound to $H_*$ with singular parts $-2\epsilon aF$ and $-2\epsilon bG$ and respective regular parts $W+2\epsilon af$ and $W+2\epsilon bg_1$. Again both regularizations are $W$ and the coefficient restrictions in (5) hold for all sufficiently large $m$. Use
$$
 \epsilon\Phi(H)\ \ge\ (1+\epsilon)\Phi(W)-\Phi(H_*).
$$
This costs only one logarithm. Subtracting the two single-variable log moments cancels all linear centerings, so each mixed difference in (2) is
$$
 m a b V(f,g_1)+O_*(m^{13/15}).
$$
In this final comparison take **the same** $\delta=n^{-4/15}$, $\epsilon=1/\log n$ in all four blocks. Every estimate above is unchanged since $n-2\le m\le n$. The displayed leading terms sum to zero exactly, since $\sum mab=0$. This proves the claimed power saving.

## 6. Cancellation through order one when one corner is regularized

There is also a regime in which the mixed sum itself can be proved to tend to zero. In the **mixed differences only**, keep $F=\log(1-x)$ unchanged and replace $G$ by $G_\epsilon=\log(1-(1-\epsilon)y)$, with the same $\epsilon$ in all four blocks. Denote the resulting quantity by $C_n(\epsilon)$, with $C_n(0)=C_n$. Equivalently the deformed full log determinant is $A_n+C_n(\epsilon)$, keeping both pure factors of (2) exact. This definition deforms only the mixed remainder. No kernel interpretation is assumed.

For $n^{-1/10}\le\epsilon\le1$,
$$
 |C_n(\epsilon)|\lesssim_* n^{-1}\epsilon^{-7}.
 \tag{10}
$$
In particular it tends to zero even at the moving cutoff $\epsilon=n^{-1/10}$. It follows that **the entire unresolved part up to $o(1)$** is the change in the mixed terms over $0\le\epsilon\le n^{-1/10}$.

### The exact crossing input

Keeping the notation of §3, a mixed term is
$$
 \Phi_a(bG_\epsilon)-\Phi_0(bG_\epsilon)
 +b\int_0^a B_c(F,G_\epsilon)\,dc .
 \tag{11}
$$
The signed integral without its prefactor is the change of mean. In a fixed $j$ block, set $B=B_j$, $D_k^*=2k+a+B+1$. The matrix element from $k$ to $k+h$, $h\ge1$, of $F$ is
$$
 -\frac{\sqrt{D_k^*D_{k+h}^*}}{h(D_k^*+h)}
 \prod_{\nu=k+1}^{k+h}\sqrt{\frac{\nu(\nu+a)}{(\nu+B)(\nu+a+B)}}.
 \tag{12}
$$
We only need entries at the upper cut, so in (12) take $D_k^*>0$. To check it, differentiate the Jacobi eigen-equation in $B$. The operator derivative is $x\partial_x$, and differentiating orthogonality gives
$F_{k,l}=-\langle p_k,x p_l'\rangle/(\lambda_l-\lambda_k)$ for $l>k$, where the prime here means the spatial derivative and $\lambda_i=i(i+a+B+1)$. For $B>0$ integration by parts gives the numerator before the minus sign as $B\langle p_l,p_k/(1-x)\rangle$. Subtract $p_k(1)p_l/p_l(1)$ in the second slot and divide by $1-x$ to get a polynomial of degree below $l$. Finally $B\langle p_l,p_l/(1-x)\rangle=D_l^*$, by integrating the derivative of $x^{a+1}(1-x)^B p_l^2$. The endpoint Jacobi values yield (12), and continuity or analytic continuation gives the needed remaining parameters. In fact on the segment between $0$ and $a$ one has $B\ge0$.

### Keeping the sign sums inside the local expansion

Let $R=\lceil C_3\epsilon^{-3/4}\log^2 n\rceil$ with large fixed $C_3$. Use coordinates $(d-m,j)$, so every cut has the same location. Each trace in (11) can be evaluated up to $O(n^{-8})$ using density entries within depth $R$ and boxes of radius $2R$ there. For $\Phi$ use the two polynomial approximations of §3 just for $Y$, whose highest condition ratio is $\epsilon^{-1/2}$. The inner degree is $O(\epsilon^{-1/2}\log n)$ and the outer degree $O(\epsilon^{-1/4}\log n)$. For the covariance approximate $G_\epsilon$ in operator norm by a polynomial of degree at most $R$ with error $O(n^{-20})$, and sum the $F$ crossing along $j$ only for jumps $h\le R$. Here $\|QFP\|_{\rm HS}=O(\sqrt n)$ from §4. Pairing the omitted operator error costs at most a further factor $O(n)$ for the square root of the rank. For the kept entries use the exact $G_\epsilon$ on the box by the same polynomial approximation. There are at most $O(nR^2)$ crossing entries.

We detail the uniform error bookkeeping since a leading-order Laurent replacement without the sign sum does not suffice. Write $Y_0$ for the restriction of the frozen $Y$ at $\rho=j/n$ and $Y_c$ for the actual restriction in the tilted basis. For sites $5R<j<n-5R$, throughout the box we have
$$
 Y_c=Y_0+\frac1n Y_{[1]}+
 O\left(\frac{R^2}{n^2}+\frac{1}{n(n-j)}+\frac{1}{j^2}\right),\qquad
 F_{k,k+h}=F_{[0]}+\frac1n F_{[1]}+
 O\left(\frac{R^3}{n^2}+\frac{1}{n(n-j)}\right).
 \tag{13}
$$
The first-order coefficients are affine in $a,b,c$ with size $O(R)$, the zeroth orders independent of them. In the first formula the error uses operator norm. To verify these facts:

1. In the two connections of §3 the longitudinal degree is $k=n-j+O(R)$ with parameter shift $m-n=-1-a-b$, and $B=2j+O(R)$. Every square root of paired numerator factors is their arithmetic mean up to $O(1/(n-j))$ for $k$-size factors, or $O(1/n)$ for $(k+B)$-size factors. The within-pair differences are bounded even when the common shift is $O(R)$. Denominators are of size $n$. Expanding their reciprocals to first order gives the first two error terms. The recurrence for the transverse factor $t$ at index $j'$ uses diagonal $1/2+O((j')^{-2})$ and off-diagonal $1/4+O((j')^{-2})$. The latter follows by expanding the two fixed-exponent connections in their Gram product, where the terms of order $1/j'$ cancel. This explains the last error term and its absence for $F$.
2. Each ratio in (12) has zeroth order $(1-\rho)/(1+\rho)$, first-order correction $O(R/n)$, and the same first two errors as in the first formula. Products of at most $R$ such factors have at most the sum of individual errors plus $O(h^2R^2/n^2)$ from second and higher orders: the factors at order zero are bounded by one, and $R^2/n=o(1)$. The prefactor has modulus at most $1/h$, and its departure from $1/h$ in magnitude is $O(h/n^2)$ by the geometric-mean identity. This gives the $R^3/n^2$ error in the second formula, without relying on geometric decay at small $j$.

For the centered density use that as a function of a positive contraction $Y$ each diagonal of
$$
 \log\big(P(1-(1-\epsilon)Y)^bP\big)-bP G_\epsilon(Y)P
$$
has first derivative bounded by $O(\epsilon^{-3/2})$ and second derivative by $O(\epsilon^{-3})$. Indeed the first two derivatives of the power are bounded by $O(\epsilon^{b-1})$ and $O(\epsilon^{b-2})$ by the integrals of the resolvent for exponents $\pm1/2$. The logarithm after compression costs at most $\epsilon^{-\max(b,0)}$ per derivative, using its integral. These bounds also suffice for entries of $G_\epsilon(Y)$ itself. Use Taylor along the segment between the two positive contractions. The error for each entry after the affine approximation is bounded by
$$
 O\left(\epsilon^{-3}
  \left[R^3/n^2+1/(n(n-j))+1/j^2\right]\right).
$$
A direct sum of the last term at fixed $R$ would lose the constant. Instead, keep the transverse recurrence **exact for a fixed $b$** in the reference matrix and cancel before estimating, as follows.

Use as reference the leading connection coefficients $u,t$ of §3 with the actual $j'$ recurrence of the transverse Jacobi matrix for $b$. This is still a positive contraction on the box: before restriction, Fourier transform the unrestricted degree index. In each fiber the transverse matrix for $y$ is the Jacobi contraction for $t$ conjugated by a diagonal phase in the $j'$ index, times $1-X$. Indeed the two-connection raising factor $z(u-tz^{-1})^2$ has modulus $1-X$, and the diagonal has the same real multiplier. This reference differs from $Y_0$ by $O(j^{-2})$, but agrees across both choices of $a$ for given $b$. In (13) expanded about this reference there is **no** $j^{-2}$ in the remainder. The leading and linear coefficients of $Y_c$ now use the actual transverse entries, which alter the linear coefficient by $O(R/j^2)$. This convention retains the common $j$ even though the two cuts are shifted.

For $\Phi_a-\Phi_0$ the zeroth order drops out and the first-order term is proportional to $a/n$ at fixed $b$, since the affine coefficient changes only in $c$. It cancels on summing the two $a$'s. For the covariance first work at fixed $b$ with this same reference, and set $c=\tau a$, $0\le\tau\le1$. Each product $F_{k,k+h}(G_\epsilon)_{k+h,k}$ has a zeroth term independent of $a$ and first correction affine in $a$. Multiplication by $ab$ and summing in $a$ retains only the coefficient of $a$ in that correction times $b/(2n)$. With the frozen transverse recurrence that coefficient would be independent of $b$, by the original affine expansion. Using the exact recurrence changes it by at most $O(\epsilon^{-3}R/j^2)$ by the derivative bounds and (13). Thus summing in $b$ leaves at most $O(\epsilon^{-3}R/(nj^2))$ from this term. All Taylor remainders for either calculation are bounded per entry by
$O(\epsilon^{-3}(R^3/n^2+1/(n(n-j))))$.
There are at most $O(R^2)$ entries per $j$, hence the total cost on the interior is $O_*(\epsilon^{-3}R^5/n)$.

At the two ends discard no entire leading term without cancellation. In the centered difference at fixed $a,b$ the matrices at $c=a,0$ differ by $O(1/n)$ even for $k$ near zero, since $c$ moves only the large denominator and the $k+B$ factors in the connections. The boxes in this difference have identical shape. The cost is $O(R^2\epsilon^{-3}/n)$. At $j\le5R$ compare the covariance entries for opposite $a$ at fixed $b$. The lower edge at $j'=0$ is identical, all longitudinal indices are large, and the matrices differ by $O(1/n)$ by the exact connections. The products in (12) differ by $O(1/n)$ as well, since the $h$ differences are divided by $h$. The leading terms cancel against the signed integration lengths. At $j\ge n-5R$ each kept crossing (12) is itself $O(R/n)$ by its first factor, whether or not a site is missing in another block. The two ends cost $O_*(\epsilon^{-3}R^4/n)$ in total. Since $3+5(3/4)<7$, these bounds give (10).
## Limits and checks

The comparison on finite windows in §3 takes absolute errors before summing the four signs. It loses precisely the type of subleading cancellation one would need to settle the constant. The algebraic checks in the companion file verify the generating identity and small-parameter expansions. The numerical comparison uses the two intervals reported in ZC §8. They do not enter the asymptotic proof.

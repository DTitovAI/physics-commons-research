# A computable Chern-band hopping penalty and a strict benefit from signed profiles

## 1. Answer and dependencies

Use [PC-91266](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91266) with the disk cutoff, total Euclidean coefficient norm including the constant and both signs, $1\le |h|\le2$, degree $+1$ and the stated order of limits. Write $a=\operatorname{arcosh}3$, $C_0=a^2/(2\pi)$, $w=\pi^2/8$. The answer is **yes**. My value specification is a real number given by two convergent rational bounds with a stopping test (Section 5). In particular, setting $A=a^2\pi/8$,

$$
 \lim_{M\to\infty} M^2(L(M)-C_0)= A q,\qquad
 \frac{33552943}{122472000}\ \le q <\ \frac{559}{1875}.
 \tag{1}
$$

This puts the requested limit between 0.33429 and 0.36380. The interval is an initial enclosure, not the precision limit of the specification. There is no assertion of an elementary closed form.

**Prior results used.** The existence and variational evaluation are due to [Yue Ma, submission 12458](https://github.com/OpenRSI-Foundation/physics-commons/issues/12458). I use [Ma, fixed proof, (1)–(2) and Section 2](https://github.com/yuema137/physics-commons-tasks/blob/481f584d72be0287de4ed4970e6aaa3d540338b5/results/pc-091266-hopping-edge/edge.tex) as mathematical inputs. These are research submissions. This argument does not constitute an independent verification of the reduction from bands. Ma uses [Zhang and Cui, analysis for 11327](https://github.com/DelicateNorman/chern-hopping-budget/blob/0bb7f2f091a23449e0a2186e666c281c5cea781a/proof.md), in turn using [Rupflin and Woodward, Theorem 1.1](https://arxiv.org/abs/2603.25361v1). The revised [Sun, 12395](https://github.com/DavetheSlayer/physics-commons-solutions/blob/9fdce6f93863ace5b7b7248a1c98ff2eb845f0ff/pc-91266/proof.md) gives $C_0/3$ on the lower side. Ma's explicit upper test gives $A/3$. Below I improve both endpoints, show that signs are essential, rule out compact attainment and make the constant computable from both sides.

Here are the exact inputs and scaling. Extend real functions by zero to the negative line, take $k(x)={\bf1}_{x>0}/\sqrt{\pi x}$, $Db=(k*b)'$ in distributions, and write $B(z)=\int e^{-zx}b(x)\,dx$. Ma gives the answer $2C_0\inf\int x\beta(x)\,dx$ for smooth compactly supported profiles on the open positive half-line of mass one, Fourier modulus at most one, $\|D\beta\|_1\le\sqrt{8/\pi}$. The range liminf at each fixed budget has already been taken there. Put $b(x)=w\beta(wx)$. Then $Db(x)=w^{3/2}(D\beta)(wx)$ and $2C_0 w=A$. Thus $q$ is the infimum of $m(b)=\int xb(x)\,dx$ subject to

$$
 b\in C_c^\infty(0,\infty;\mathbb R),\qquad
 \int b=1,\qquad |B(it)|\le1\ (t\in\mathbb R),\qquad
 \|Db\|_{\rm TV}\le\sqrt\pi .
 \tag{2}
$$

Compact $L^1$ tests on $[0,\infty)$ with the same constraints, allowing measures for $Db$, give upper bounds by convolution with a smooth probability in $(\eta,2\eta)$ and passage to $\eta\downarrow0$. The precise extra recovery input for the lower algorithm is stated in Section 5.

## 2. A sharp one-sided envelope and a contraction test

Let $\mu=Db$. It has zero total mass by $\mathcal L\mu(z)=\sqrt z\,B(z)$ at $z\downarrow0$. Hence its positive mass is at most $\sqrt\pi/2$. Since $k*k={\bf1}_{x>0}$, $b=k*\mu$. In particular

$$
 F(x)=\int_0^x b\le \sqrt x,\qquad
 K(x)=\frac{1}{2\sqrt x}\quad(x>0).
 \tag{3}
$$

Indeed integrate $k$ against the positive part. More generally $\int bJ\le\int KJ$ for nonnegative decreasing compactly supported tests $J$ by integration by parts or layers. For $b\ge0$, $m(b)=\int_0^\infty(1-F)\ge1/3$. Equality in the enlarged positive class requires $b_0=K{\bf1}_{(0,1)}$ a.e., and this is precisely Ma's trial after rescaling. Thus the infimum with the positivity restriction is exactly $1/3$.

For signed $b$ in (2), let $T$ be causal convolution by $b$ on $L^2(0,\infty)$, a contraction by the Fourier bound. For a real nonnegative decreasing function $f$ of compact support on the half-line (bounded suffices) set
$g(s)=\int_0^\infty K(x) f(s+x)\,dx$. Suppose $g(0)\le1$. Then

$$
 m(b)\ \ge\ 2\int_0^\infty f(x)(1-\sqrt x)\,dx
       -\|f\|_2^2+\|g\|_2^2.                       \tag{4}
$$

To see this, take $v_r(x)=e^{-rx}$ and apply $I-TT^*\ge0$ to $v_r-f$. We have $T^*v_r=B(r)v_r$, $(1-B(r)^2)/(2r)\to m(b)$ and $Tv_r\to F$ on compact intervals. Expanding and passing to the limit gives
$m(b)\ge 2\langle f,1-F\rangle-\|f\|^2+\|T^*f\|^2$. Replace the last square by $2\langle g,T^*f\rangle-\|g\|^2$. The terms linear in $b$ now sum to $-2\int b(x)J(x)\,dx$, where
$J(x)=\int_0^\infty f(x+s)(1-g(s))\,ds$ is decreasing and nonnegative. By (3) we may replace $b$ in this term by $K$ for a lower bound. The resulting expression is (4), since the adjoint integral against $K$ is $g$.

Take $d=4/3$, $u=(1-x/d^2)_+$, $p=29/20$, $l=-13/32$ and $f=p u+l u^2$. It is decreasing on its support and
$g=d[(2p/3)u^{3/2}+(8l/15)u^{5/2}]$, so $g(0)=1$. The right side of (4) equals

$$
 d^2\left[p+2l/3-2d(4p/15+16l/105)-(p^2/3+pl/2+l^2/5)
 +d^2(P^2/4+2PQ/5+Q^2/6)\right],
 \quad P=2p/3,\quad Q=8l/15 .
$$

This is the lower fraction in (1).

## 3. An explicit signed improvement

Let $s=18/25$, $\epsilon=11/100$. Put
$$
 H(u)=u(2-u)^2/3\quad(0\le u\le2),\quad H=0\ \text{elsewhere},
 \quad G(x)=H((x-1)/s),\quad h=G',\quad b=b_0+\epsilon h.
$$
The derivative is taken a.e. There are no atoms in $h$. We have $\int h=0$, $\|h\|_1=64/81$, $\int G=4s/9=8/25$ and $m(b)=1/3-\epsilon\int G=559/1875$.

**Variation.** Direct integration of $k*b_0$ (constant up to 1, then $\arcsin(1/\sqrt x)/\sqrt\pi$) yields
$$
 Db_0=\frac{\sqrt\pi}{2}\delta_0
   -{\bf1}_{x>1}\frac{dx}{2\sqrt\pi\, x\sqrt{x-1}} .
$$
For $x=1+su$, $0<u<2$, the density of $Dh$ is
$$
 \frac{4/3-16u/3+8u^2/3}{s^{3/2}\sqrt{\pi u}} .
$$
This follows by convolving $k$ with the jump $4/(3s)$ at 1 and the ordinary derivative of $h$ on the interval. The jump at the right end is zero. The numerator is at most $4/3$. Thus $Dh$ divided by the absolute tail density of $Db_0$ is at most $8(1+2s)/(3s)$ there. For $x>1+2s$ the density is
$\frac{3}{4\sqrt\pi}\int G(y)(x-y)^{-5/2}\,dy$. The same ratio is decreasing there, since $x\sqrt{x-1}/(x-y)^{5/2}$ decreases for $y\ge1$. The one-sided limits agree at the right end by the bounded derivative integral for $h$ away from its initial jump. Multiplication of the ratio bound by $\epsilon$ gives $671/675<1$. The tail stays negative, the atom is unchanged and the derivative has zero total mass. Hence its variation is $\sqrt\pi$.

**All frequencies.** Write $\widehat b_0(t)=B_0(it)$, with the same convention for the perturbation. For $t\ge9/4$, splitting $b_0$ into the constant $1/2$ on its interval and a positive remainder gives
$$
 |\widehat b(t)|\le 1/2+|\sin(t/2)|/t+\epsilon\,64/81 < 1.
$$
On $[9/4,2\pi]$ the middle term is decreasing and at $9/4$ is bounded by using $\sin x\le x-x^3/6+x^5/120$. Beyond $2\pi$ use $1/(2\pi)$.

For $0\le t\le9/4$, take independent $Y,Y'$ with density $b_0$ and put $A_j=\int G(x)\mathbb E(x-Y)^j\,dx$. Since $\widehat h=it\widehat G$, $|\widehat h|\le t A_0$ and
$$
 \Re(\widehat h\,\overline{\widehat b_0})
  = t\int G(x)\mathbb E\sin(t(x-Y))\,dx
  \le A_1t^2-A_3t^4/6+A_5t^6/120 .
$$
Here $x-Y\ge0$ on the integration domain. Use the global upper polynomials for cosine through degree four and sine through degree five on the positive axis, obtained by successive integrations starting at $\cos x\le1$. Also
$$
 |\widehat b_0|^2=\mathbb E\cos(t(Y-Y'))
 \le1-\tfrac4{45}t^2+(2/9-8/21+6/25)t^4/24 .
$$
Using $\mathbb E Y^j=1/(2j+1)$ and $\int_0^2 u^jH(u)\,du=2^{j+5}/[3(j+2)(j+3)(j+4)]$ gives
$$
 \tfrac4{45}-2\epsilon A_1-\epsilon^2 A_0^2
 =584/3515625,\qquad
 2\epsilon(A_3/6-(9/4)^2 A_5/120)
 -(2/9-8/21+6/25)/24
 =40385154736/5767822265625 .
$$
Both are positive. Thus $|\widehat b|^2\le1$ also on this interval and, by reality, everywhere. Smoothing proves the upper bound. Section 4 makes it strict.

## 4. No compact profile attains the optimum

Take any compact real $L^1$ profile $b$ satisfying the constraints of (2) in the measure sense, supported in $[0,L]$. Beyond $L$, $Db$ has density
$-\frac1{2\sqrt\pi}\int b(y)(x-y)^{-3/2}\,dy\sim -x^{-3/2}/(2\sqrt\pi)$.
Choose an open bounded interval strictly beyond a point from which this density is negative and bounded away from zero after multiplying by $x^{3/2}$.

There are only finitely many positive contacts $t_j$ with $|\widehat b(t_j)|=1$, by decay at infinity and real analyticity of the squared modulus, including at zero. In the chosen interval take a real smooth compactly supported $h$ with
$$
 \int h=0,\qquad \int xh=-1,\qquad \int x^2h=2(1-m(b)),
 \qquad \widehat h(t_j)=-\widehat b(t_j).
$$
These linear data are onto. The real test functions $1,x,x^2,\cos(t_jx),\sin(t_jx)$ are linearly independent on any open interval, by the exponential polynomial identity (differentiate three times and use the Vandermonde determinant). A failure of surjectivity would give a nonzero linear combination vanishing against every test on that interval.

For small positive $\delta$, $b+\delta h$ has the same variation of the half derivative. Indeed $Dh$ is bounded, zero before its support begins, has tail $O(x^{-5/2})$ by zero mass and has integral zero. The entire affected part of $Db+\delta Dh$ stays negative. At zero,
$\widehat h(t)=(it-t^2)\widehat b(t)+O(t^3)$, hence the cross term in the squared modulus is strictly decreasing to first order in $\delta$ for small nonzero $t$ with margin proportional to $t^2$. The quadratic cost is $O(\delta^2 t^2)$. Around each other contact the cross term is strictly negative by construction. Elsewhere the gap is uniform by compactness and decay. Thus one fixed small $\delta>0$ works at every frequency. The first moment falls by $\delta$ and smoothing costs arbitrarily little. In particular **no compact profile**, even a signed one in the enlarged class, is optimal.

## 5. Value to arbitrary precision

Here are explicit algorithms that do not require an oracle for optimization over functions. They give (1) a meaning even when many more digits than the initial enclosure are required. Complexity may be large. Only the analytic initial enclosure is evaluated in this submission.

**Lower programs.** Take the closed variation ball $\|\sigma\|_{\rm TV}\le1$ of real signed measures on the compactified ray $[0,\infty]$. For $\Re z>0$ put
$$
 B(z)=\sqrt\pi\, z^{-1/2}\int e^{-zx}\,d\sigma(x)
$$
with the principal root and integrand zero at infinity. Minimize $u\in[0,1]$ subject to
$$
 \Re(e^{i\theta}B(z))\le1,\qquad
 1-B(v)\le uv\quad(v>0).                            \tag{5}
$$
Use dense rational points in each argument. Continuity gives all arguments. A kernel in (2) with moment at most 1 gives $\sigma=Db/\sqrt\pi$. Its transform is the Poisson extension of its Fourier values by causality. The second constraint follows from
$$
 \frac{1-B(v)}v =
 \frac2\pi\int_0^\infty\frac{1-\Re B(it)}{v^2+t^2}\,dt
 \ \uparrow\ m(b) \quad(v\downarrow0).
 \tag{6}
$$
Conversely, discard a possible atom at infinity. The transform in (5) is contractive inside and has continuous boundary values off zero by dominated convergence. Formula (6) still holds with the right limit denoted by $m_B\le u$. For instance apply the Poisson formula first on $\Re z>\eta$ to the exponentially damped Abel convolution and pass to the limit by boundedness. The limit follows by monotone convergence. The remaining measure has total mass zero since $B(v)$ is bounded at zero.

Here the recovery lemma of Ma, Section 2, is needed. For a real measure with variation at most one and the indicated contractive boundary values with finite $m_B$, it gives $q\le m_B$. In Ma's units take the pushforward of $\sigma$ by $x\mapsto wx$ and transform $B(wz)$, since $\sqrt\pi/\sqrt w=\sqrt{8/\pi}$. Its boundary moment is $w m_B$. The lemma controls truncation by exponential tilting, correcting the modulus by a small probability mixture, smoothing and dilating. Plain truncation would not suffice. Thus the minimum of (5) is exactly $q$, attained by compactness of the variation ball in the weak star topology. The recovered Abel density $\sqrt\pi\,k*\sigma$ is locally integrable and cannot have compact support by Section 4.

For clarity, the following finite **rational** programs approximate (5).

1. Enumerate the two types of tests in (5) together by increasing height of rational arguments, breaking ties lexicographically. At stage $n$ use the first $n$ tests. Use grid $j2^{-n}$ from zero to $n$ and an extra point at infinity. Use separate nonnegative weights for the signs with combined sum at most one.
2. Approximate the real coefficient at each grid point to within $2^{-n}$ by rational arithmetic and elementary convergent series. At infinity take zero. For each test take a rational $D_z>\sqrt\pi\max(\sqrt{|z|},1/\sqrt{|z|})$, using $z=v$ for the second type. A fixed choice per test is $4(1+|\Re z|+|\Im z|+1/\Re z)$. Relax the right side of each inequality by
$$
 (1+D_z)2^{-n}+D_z/(1+n\Re z).
$$
The derivative in the ray coordinate is bounded by $D_z$, and the part beyond $n$ has coefficient at most $D_z e^{-n\Re z}$. Moving mass down to the grid or out to infinity therefore costs at most the stated slack.
3. Solve the finite rational linear program for the least $u$ by vertex enumeration, for example. Keep the largest lower bound so far, including (1). Every exact feasible measure gives a feasible discretization. Along any convergent subsequence of minimizing measures and objectives with $n\to\infty$, each fixed test passes to the limit since its coefficient is continuous on the compactification and its slack and rounding errors tend to zero. Subsequences exist by compactness and metrizability on this bounded ball. Thus the lower bounds tend to $q$.

**Upper programs.** Dovetail enumeration of all continuous rational polygons of compact support strictly inside the positive ray, zero at the outer knots, integral one. Here a polygon is a piecewise linear density and may change sign. Apply the following sufficient tests at increasing rational precision, interleaving all candidates and all finite certificate sizes. Retain the smallest certified first moment and the initial bound (1).

* Certify strict variation slack. If $d_j$ are slope jumps at $x_j$, the derivative density is $(2/\sqrt\pi)\sum d_j\sqrt{(x-x_j)_+}$. Up to a rational cutoff $N>L$ beyond the support, upper sums with rational square root enclosures converge to its absolute integral by continuity. The remaining integral is at most $\|b\|_1/\sqrt{\pi(N-L)}$, by the tail formula in Section 4. Increase $N$ and refine independently.
* Check positive signed variance $V=\int x^2b-m(b)^2$. At low frequencies,
$|\widehat b|^2\le1-Vt^2+t^4 L^4\|b\|_1^2/24$ by the absolute Taylor remainder on the double integral. For high frequencies use $\|b'\|_1/|t|$. On the intervening compact positive interval use mesh evaluations with rational enclosures and Lipschitz bound $L\|b\|_1$. The integrals of the linear pieces against the exponential are elementary, or one can integrate its power series with a uniform remainder. These certificates succeed for every such polygon with positive variance, strict variation slack and strict modulus off zero.

To prove density, first slightly dilate any test in (2) outward, so its derivative variation drops by the inverse square root of the dilation factor. Convolve with a short smooth positive probability of positive variance supported to the right. It gives strict modulus off zero and positive variance since the original signed variance is nonnegative by the modulus bound at zero. The moment increases arbitrarily little. Approximate on a common compact interval by rational polygons in $W^{1,1}$, dividing by their rational integrals to normalize. The derivative variations converge by the local $L^1$ convolution bound for $k*b'$ and the uniform tail estimate. The variance and the middle frequency gap persist. Low and high cutoffs can be chosen uniformly for all sufficiently close polygons. Each certified polygon gives a genuine upper bound by the smoothing observation in Section 1. This proves convergence from above.

For any positive rational tolerance stop when the difference of the running bounds, after multiplying by enclosing rational bounds for $A$ with increasing precision, is below that tolerance. The proofs of convergence ensure termination. For example one can enclose $\pi$ by alternating arctangent series and $a=\log(3+\sqrt8)$ by bisection and the exponential series. This prescription, together with the fixed band reduction, specifies the value without leaving a choice of an optimizer or a convergence rate as an extra input.

## References

- [Yue Ma, submission 12458](https://github.com/OpenRSI-Foundation/physics-commons/issues/12458)
- [Ma, fixed proof, (1)–(2) and Section 2](https://github.com/yuema137/physics-commons-tasks/blob/481f584d72be0287de4ed4970e6aaa3d540338b5/results/pc-091266-hopping-edge/edge.tex)
- [Zhang and Cui, analysis for 11327](https://github.com/DelicateNorman/chern-hopping-budget/blob/0bb7f2f091a23449e0a2186e666c281c5cea781a/proof.md)
- [Rupflin and Woodward, Theorem 1.1](https://arxiv.org/abs/2603.25361v1)
- [Sun, 12395](https://github.com/DavetheSlayer/physics-commons-solutions/blob/9fdce6f93863ace5b7b7248a1c98ff2eb845f0ff/pc-91266/proof.md)

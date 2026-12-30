# An exact series and a larger attainable transverse response in the MC direction

## 1. Value and scope

Use [PC-90172](https://github.com/OpenRSI-Foundation/physics-commons/issues/1906), with $a=-4+i$, $b=4+3i$, $f=2/5$, and $\epsilon=b+(a-b)\chi$ on the three-torus. The two endpoints and the affine probe are
$$
 M=(-22+46i)/13,\quad C=(244+3071i)/485,\quad
 H(z)=\operatorname{Re}\frac{z-(M+C)/2}{i(C-M)}.
$$
For a periodic cell write $E_*$ for its corrected unit fields as columns, $J_*=\epsilon E_*$ for the flux matrix, and $A=\langle J_*\rangle$. The requested support is taken on the slice $\operatorname{diag}(\lambda,z,z)$ of the tensor closure. No axial entry is fixed.

My answer is the following absolutely convergent series of rational numbers. Put $b_1=0.254343112964/64$, and for $n\ge2$ use the rational coefficients $a_n$ in §§3–4 and $b_n=\max(b_{n-1},a_n)$. Then
$$
 \boxed{\displaystyle H_*=0.254343112964+64\sum_{n=2}^\infty(b_n-b_{n-1}).}       \tag{1}
$$
The operations defining a term are finite integer and rational arithmetic with explicit sizes. They involve no choices of textures, solutions of cell equations or unknown coefficients. I give a universal upper proof and approaching examples, the first verification option in the proposal. Section 5 adds a finite-order bound for every symmetric cell in terms of the unresolved Fourier tail, and §6 bounds the latter for a bounded perimeter. This is an exact series with one-sided partial sums. I have no uniform error modulus for arbitrary geometry and no practical two-sided decimal algorithm. In particular the series alone does not certify a strict gap from the Bergman–Milton ceiling.

For comparison the numerical bounds are
$$
  0.254343112964<H_*\le(\sqrt{1261}-19)/60 .
$$
The left side comes from a new finite layered witness in §7. The right side is the classical comparison in the proposal. Neither a conjectured boundary shape nor sufficiency of layered designs is assumed.

## 2. The closure can be probed by exactly symmetric cells

Write $R$ for a rotation through $\pi/2$ about axis 1. We can use just indicators invariant under $R$. The effective tensor is complex symmetric, since its bilinear form is $\langle E_*^T\epsilon E_*\rangle$ by the weak equations. For an invariant indicator it commutes with $R$, hence is of the required diagonal form. For estimates use the Hermitian inner product and the Frobenius norm. The imaginary part of the coefficient is at least 1 and $|\epsilon|\le5$. Testing with the potential gives
$$
 \|E_*\|_2^2\le\operatorname{Im}\langle\operatorname{tr}J_*\rangle
 \le5\sqrt3\|E_*\|_2,\qquad \|J_*\|_2\le25\sqrt3.
$$
For any trial fields $E$ of mean $I$ with gradient fluctuations and columnwise divergence-free $J$, let $D=\|J-\epsilon E\|_2^2$. Testing against the potential difference yields
$$
 \|E-E_*\|_2\le\sqrt D,\qquad\|J-J_*\|_2\le6\sqrt D.                         \tag{2}
$$

Suppose now that a sequence of cells at fraction $f$ has tensors $A_j\to A_0=\operatorname{diag}(\lambda,z,z)$. Cut the centered cube into four prisms by the two transverse coordinate planes. Tile one prism by the $j$th cell at scale $1/N$, $N$ even, and use its rotated copies in the other prisms. Every prism contains whole small cubes so the fraction is exactly $f$. The resulting indicator is invariant. The target coarse fields are $I,A_0$ in every prism since $R A_0 R^T=A_0$.

Here and in §7 one can glue fields in finitely many slabs or prisms as follows. The piecewise coarse electric fields must be potential loadings of unit mean and the piecewise coarse fluxes must be solenoidal with matching normal components. In each piece insert the periodic fluctuations around the child means for its prescribed loading. Cut off the potentials before differentiating, in strips of width $\delta$ near the interfaces. Use skew potentials for the solenoidal fluctuations. For a mean-zero solenoidal column $j$, the coefficients $(\hat j_a m_b-\hat j_b m_a)/(2\pi i|m|^2)$ at frequency $m\ne0$ define a skew $H^1$ matrix with row divergence $j$. The same formula applies to real and imaginary parts. Derivatives of the cutoffs cost $O(1/(N\delta))$ in $L^2$ at fixed precursor since the potentials scale by $1/N$. The missing fluctuations have limiting strip norm $O(\sqrt\delta)$ by averaging their periodic squared norms, by counting whole cubes and boundary cubes. The remaining mismatch is at most the error of the child mean currents. Send $N$ to infinity along compatible multiples, $\delta$ to zero and then the precursor error to zero. Equation (2) gives convergence of the effective tensors. Applied to the four prisms, it proves the asserted density. This avoids assuming that a nearly diagonal tensor can simply be projected onto the desired slice.

## 3. Eliminating the volume constraint inside a polynomial

Put $\ell(J)=H((\langle J_{22}\rangle+\langle J_{33}\rangle)/2)$. It has Lipschitz constant at most 1 in $L^2$ since $|C-M|>1$. In particular $|\ell(J_*)|<64$ by §2 and the endpoint values. For $t\in[0,1]$ we probe whether the response can exceed $64t$.

Fix $n\ge2$, put $K=(2n+1)^3$, and take both real sines and cosines for the frequencies $0<|m|_\infty\le n$, first nonzero entry positive, with phases $2\pi m\cdot x$. For each sinusoid use independent complex $3\times3$ coefficient matrices for two arrays. In the electric array left-project by $m m^T/|m|^2$ and add the constant $I$. In the flux array use the complementary projection and add a free complex matrix. Finally project each resulting field $X$ to
$$
 \tfrac14\sum_{j=0}^3 R^j X(R^{-j}x)R^{-j}.
$$
This preserves compatibility and the required electric mean. Call the fields $E,J$. Each original free real or imaginary part is $128(2u_i-1)$. Add a final parameter $\alpha\in[0,1]$ without rescaling. Thus
$$
 u\in[0,1]^d,\quad d=36K-18+1,\quad U=10^{12}(d+1)^2.
$$
The Fourier truncations for an invariant cell fit by §2, since each real or imaginary coefficient is bounded by twice the $L^2$ norm and the frequency cube is invariant.

For $c=a,b$ put $L_c=|J-cE|^2$ pointwise, $\Delta=L_a-L_b$. Define the proof quantity
$$
 G=\langle L_b\rangle+\mathcal L_f(\Delta)
       +\alpha(64t-\ell(J))+64\alpha^2 ,
$$
where $\mathcal L_f(X)$ is the integral of the lowest fraction $f$ of a real random variable (quantile integral over $[0,f]$, without division by $f$). For $\Delta$ this means choosing phase $a$ on a sublevel set, splitting the threshold level if necessary. It minimizes $\langle\chi\Delta\rangle$ because swapping any mass from above to below the threshold decreases the integral. All strict sublevels are invariant. A threshold level can be split invariantly by the first spatial coordinate, whose slices have zero three-volume. Thus the two terms at the start of $G$ give exactly the minimum squared defect at prescribed volume for these trials. In particular, by (2) for the minimizing indicator,
$$
 G\ \ge\ \alpha(64t-\ell(J_*))+D-6\alpha\sqrt D+64\alpha^2
 \ \ge\ \alpha(64t-\ell(J_*)).
$$
A strictly negative $G$ forces $\alpha>0$ since at zero only the squared defect remains. It proves attainability above the probe.

The pointwise norms of $E,J$ are at most $130(d+1)$ and their Lipschitz constants for max-distance on the parameter cube are at most $256d$, by summing individual real-coordinate contributions. It follows that $|G|$ and its Lipschitz constant in $(t,u)$ are bounded by $U$. Indeed $|J-cE|\le780(d+1)$ with Lipschitz constant $\le1536d$. Taking a minimum over a common set of indicators preserves the resulting Lipschitz bound. Also $|\Delta|\le U$.

Here are explicit polynomial instructions to replace $\mathcal L_f$. Set $m=(16nU)^2$, $y=(\Delta+U)/(2U)$, and put
$$
 p_j=\operatorname{CT}{m\choose j}y^j(1-y)^{m-j},\quad
 F_j=\sum_{i=0}^j p_i .
$$
CT keeps the zero spatial Fourier coefficient by using Laurent monomials for exponentials. In squared complex norms use conjugation with reversal of frequencies. The real coefficient arithmetic is rational. For real $z\in[0,1]$ set
$$
 B(z)=\sum_{i=0}^m(f-i/m)_+{m\choose i}z^i(1-z)^{m-i}.
$$
Use the polynomial
$$
 P=\operatorname{CT}L_b - fU+\frac{2U}{m}\sum_{j=0}^{m-1} B(F_j)
                +\alpha(64t-\ell(J))+64\alpha^2 .
$$
To check the error, select a uniform point, draw a conditional binomial $X$ with parameters $(m,y)$, and set $Z=-U+2UX/m$. Then $Z$ has grid masses $p_j$ and $\mathbb E|Z-\Delta|\le U/\sqrt m$ by conditional variance. The bottom integral changes by at most this error, since on the common probability space it is an infimum over weights in $[0,1]$ of mean $f$ (thresholding with a fractional tie proves equality). Counting the amount of the bottom fraction crossing each gap between grid points gives
$$
 \mathcal L_f(Z)=-fU+\tfrac{2U}{m}\sum_{j<m}(f-F_j)_+.
$$
A second binomial variance bound gives $|B(z)-(f-z)_+|\le1/(2\sqrt m)$. Together $|P-G|\le2U/\sqrt m\le1/n$. This device introduces no relaxed volume in the recovered cell.


## 4. Rational arithmetic for the threshold

Here is the same integration device used in the companion analysis of PC-91160. It is included in full. Set
$$
 r=2nU,\quad R=n r^d,\quad q=16n^2U^2\big(n+(d+1)r\big),\quad
 w=\tfrac12-(P+3/n)/(8U).
$$
Write $\mathcal I$ with a variable subscript for the linear rule taking each monomial in the indicated variables to the product of $1/(j+1)$ for its exponents $j$, leaving other variables untouched. Form
$$
 W=\sum_{j=q/2}^{q}{q\choose j}w^j(1-w)^{q-j},\quad
 Y=\mathcal I_u W,\quad T=1-(1-Y)^R,\quad
 \boxed{a_n=\mathcal I_t T-1/n}.                                         \tag{3}
$$
All arrays in these instructions are finite. $\mathcal I$ integrates exactly over the unit cube. The reason for the three scales in (3) is to separate the error of polynomial approximation, the small volume of a strict witness and the error of integrating a threshold.

In fact $0<w<1$ by the envelope, so all probability polynomials in (3) lie in $[0,1]$. If $G\ge0$, then $w\le1/2-1/(4nU)$ and $W\le1/(nR)$. If $G\le-6/n$, then $w\ge1/2+1/(4nU)$ and $1-W\le1/(nR)$. For either exceptional tail, each probability factor is bounded by $[w(1-w)]^{q/2}$ before the binomial coefficient. Summing gives a bound
$$
 (4w(1-w))^{q/2}\le \exp(-q/(8n^2 U^2))\le 1/(nR)
$$
by $2(n+(d+1)r)\ge 2\log n+d\log r$. Consequently

* If $G(t,\cdot)\ge0$ everywhere, then $T(t)\le RY(t)\le1/n$.
* If $G(t,u)\le-7/n$ anywhere, a cube of max-radius $1/r$ around this point intersects the parameter cube in volume at least $r^{-d}$. There $G\le-6/n$, so $RY\ge n/2$ and $T(t)\ge1-e^{-n/2}\ge1-1/n$.

There is a useful extraction rule. If $a_n>0$ then $\int_{a_n}^1 T\ge1/n$ since $T\le1$. Thus for some rational $t>a_n$ we have $T(t)>1/n$. Find one by testing rational points of this interval in order of denominator. Then $Y(t)>1/(nR)$. Fix coordinates of $u$ successively at rationals for which the remaining polynomial average stays above $1/(nR)$. Continuity and exact integration ensure termination at each coordinate. This gives $W>1/(nR)$, hence $G<0$. This search is only for recovering examples. It does not enter (3).

## 5. Upper bound for every allowed limit and matching construction

The seed $64b_1$ is strictly exceeded in §7. Each positive $a_n$ in (3) gives an attainable response strictly above $64a_n$ by §4 followed by §3. For a discrete recovery option, take an invariant grid of cubes of side $1/N$, $N$ divisible by 10. Rotation orbits have size four since the even transverse grid has no centers on the rotation axis or its half-turn fixed set. Use $f N^3/4$ orbits with smallest center values of $\Delta$. The variation on each cube tends uniformly to zero. The sorted integral for this center-sampled function is attained exactly by these orbits since ties cost the same. The discrepancy from the desired minimum for the original function is at most twice the maximum variation. Therefore the strict inequality survives for all sufficiently fine grids. This yields realizable examples independently of any laminate ansatz. In particular $64b_n\le H_*<64$, and (1) converges absolutely.

For the upper bound we prove at every order, for **every** invariant cell, the inequality
$$
 \ell(J_*)\le 64 b_n+128/n+96\eta+48/\sqrt n,                               \tag{4}
$$
where $\eta$ is the larger $L^2$ norm of the two tails discarded by truncating $E_*,J_*$ at order $n$. Take the corresponding projected coefficients in §3. They retain the exact flux mean. The original phase pattern is an admissible comparison, giving
$$
 G\le36\eta^2-\alpha\delta+64\alpha^2,\qquad \delta=\ell(J_*)-64t .
$$
Whenever $\delta>96\eta+48/\sqrt n$, choose $\alpha=\delta/128\in(0,1)$. Then $G\le36\eta^2-\delta^2/256<-7/n$. Section 4 gives $T\ge1-1/n$ over the whole initial interval of such $t$. Integration gives (4), including the case of an empty interval since $b_n\ge0$. For each fixed invariant cell $\eta\to0$ by Parseval. Passing first to the series limit in (4), and only then to arbitrary tensor limits by §2, proves the upper bound. The seed and extracted cells prove sharpness. The termwise construction thus eliminates both the cell corrector and the unknown geometry from (1).


## 6. Interface cost at finite order

This estimate can be skipped for the exact formula. If the indicator has perimeter $V$ on the torus, the tail in (4) satisfies for every integer $l\ge1$
$$
 \eta\le 2(1+K_0)D_0\left[B_0\rho^l+2\cdot24^l(V/n)^{1/4}\right],            \tag{5}
$$
where $K_0=5,D_0=9,B_0=9,\rho=49/50$. In particular one can take $l=\max(1,\lfloor\log n/(8\log24)\rfloor)$ for a bound tending to zero at any fixed perimeter cap.

For details, let $\Pi$ be the columnwise mean-zero gradient projection. Its $L^4$ norm is at most 24. For a unit direction $\theta$ let $T_\theta$ have symbol $-i\operatorname{sign}(\theta\cdot m)$, zero at zero. For real trigonometric $g$ and almost every $\theta$, $(g+iT_\theta g)^4$ has mean $\langle g\rangle^4$ by half-space support. Taking the real part, Jensen and Cauchy–Schwarz give $\|T_\theta g\|_4\le\sqrt6\|g\|_4$. The same estimate holds for any finite real array by taking a scalar product with a standard Gaussian and averaging fourth powers. Split complex coordinates into real pairs. The vector multiplier of symbol $-im/|m|$ is $2\int\theta T_\theta\,d\theta$ with uniform probability on the sphere, by rotational symmetry and mean absolute cosine $1/2$. Its negative contraction with a second copy gives $\Pi$. Both the vector and contraction steps cost at most $2\sqrt6$ by the same directional representation. Density extends these inequalities.

Write $c$ for the local scalar coefficient. Then $|c|\le K_0$, the jump is at most $D_0$, $\|E_*\|_2\le B_0$ and $|1-c/(25i)|\le\rho<1$. Hence
$$
 E_*=I+\Pi[(1-c/(25i))E_*].
$$
The first $l$ terms starting with $I$ have sum of $L^4$ norms at most $2\cdot24^l$, and their $L^2$ remainder is bounded by $B_0\rho^l$. For a translation of length $\le1/n$ the changed set has measure at most $V/n$ by the BV translation inequality (integrate the directional derivative after smoothing and pass to the limit). Hölder thus bounds the $L^2$ norm of $E_*$ on this set by the bracket in (5). Subtract the two field equations and use coercivity to bound the field difference by $D_0$ times that bracket, and the flux difference by $(1+K_0)D_0$ times it. Average the squared differences along each coordinate over $[-1/(2n),1/(2n)]$. A Fourier mode with $|m_j|>n$ receives weight $2(1-\sin(\pi m_j/n)/(\pi m_j/n))>1$ in at least one direction. Sum the three estimates and use $\sqrt3<2$. This proves (5).


## 7. An independent numerical lower estimate

Use the alternating construction of [Y. Ma, #12401](https://github.com/OpenRSI-Foundation/physics-commons/issues/12401), whose previous certificate gives $0.254331280964$. The new [tree.json](tree.json) uses different histories and weights. Record a diagonal material by $(g,x,y)$, the phase-$a$ fraction and its second and third entries. Arithmetic and harmonic interpolation with share $p$ of the second child are
$$
 A_p(x,y)=(1-p)x+py,\quad B_p(x,y)=((1-p)/x+p/y)^{-1}.
$$
Layer tangential entries arithmetically and the normal entry harmonically, since tangential fields and normal flux are constant in the two layers. The imaginary parts stay positive. These diagonal rules preserve attainability in the tensor closure. At each node with rational weights tile each slab using a refinement multiple of the width denominators. Thus volume is exact even before passage to the limit. Use the gluing proof of §2 with the diagonal layer loadings and fluxes and take child limits by continuity. This also proves that entry 1 can be omitted from the recursion.

Read rows $[l,r,u]$ in order starting at index zero, with share $p=u/10^6$ except in the last row. Nonnegative indices select earlier rows.

* For $l=r=-1$, layer $b,a$ normal to axis 3, obtaining $(p,A_p(b,a),B_p(b,a))$.
* For $l,r\ge0$, take the state at $l$ and the state at $r$ with transverse entries exchanged. Layer normal to axis 1, so the three recorded coordinates all mix arithmetically.
* For $l\ge0,r=-1$, layer the left state $(g,x,y)$ with pure $b$ normal to 3, giving $((1-p)g,A_p(x,b),B_p(y,b))$. The last row has $u=-1$, denoting the exact rational $p=1-(2/5)/g$. Thus the output fraction is exactly $2/5$.

Finish by averaging with the transverse swap in equal layers normal to axis 1. The response is $z=(x+y)/2$. Interchanging transverse coordinates is allowed by rotating the child. The witness was found by starting independently from nested chains of 68, 15, 6, 3 and 1 steps with independent child branches, optimizing by reverse differentiation, rounding, dropping zero additions and merging repeated rows. The final specification needs 14966 nodes and depth 148 including symmetrization. Only the printed integer recipe and its verification are used for the bound.

[check.py](check.py) recomputes the recipe with interval endpoints on the $10^{-230}$ grid, including the final fractional adjustment. Each product or reciprocal rounds outward. Complex inversions use conjugation and the squared norm, checking denominators and positive imaginary parts. The final dilution lies between $0.04097204601104$ and $0.04097204601105$. By [the calculation](check.txt),
$$
\begin{aligned}
 -1297349790172261 &\le 10^{15}\operatorname{Re} z\le-1297349790172260,\\
 5503474867242989 &\le 10^{15}\operatorname{Im} z\le5503474867242990,\\
 254343112964112 &\le 10^{15} H(z)\le254343112964113 .
\end{aligned}
$$
These are enclosures for an attainable limiting tensor. The margin over the previous reported lower bound is greater than $0.000011832000$.

## Sources and scope

* [Deshmukh and Milton](https://arxiv.org/abs/2507.09398), Figure 6(a) and §3, motivate the support question. [Zhang and Cui's comparison](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/54fd63e7a2116cbad980965bd262fa52cdf79704/laminate/bounds.md) gives the classical ceiling and discusses the rank-four designs.
* [Q. Qian, #2296](https://github.com/OpenRSI-Foundation/physics-commons/issues/2296) and [Y. Ma's pinned proof and tree](https://github.com/yuema137/physics-commons-tasks/tree/ed075ae90bb52dcaf1f470d69e265e6fb4e0adaa/results/pc-090172-alternating-laminate) are the sources of the nested laminate approach. The new finite example improves the reported lower estimate. No reduction to those designs is used in the upper proof.
* [Our earlier elastic calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/15537) uses moment integration and directional transforms. Here the ingredients specific to this support are the exact four-prism reduction, the ordered two-stage binomial approximation of the volume cost and the complex field defect. Section 4 shares its threshold argument with our companion Hall calculation for PC-91160.

# 5. A separate finite sufficient condition for the full area bound

Here the input is conditional. The bounds in parts 1–4 do not verify it. This extends the mixed-boundary argument of [6601, part 1](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/1-test.md) and the three-dimensional flux argument of [6645, part 4](https://github.com/DTitovAI/physics-commons-research/blob/9ad9f07281f3c142f88809443a0f171b10a0652c/pc-141-ym-c2-transverse-fillings/4-flux.md) to two transverse elongations and three center sectors. For periodic trace criteria see [Yu 4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770). For the twist and charged trace arguments see [Kanazawa, Theorem 1](https://arxiv.org/pdf/0808.3442), [Francescato, Appendix D, S1–S4](https://hexagonmath.org/pdf/2612.00919v2) which credits Sussman and Alpöge, Lemma 18.11, and [Francescato, section 5](https://hexagonmath.org/pdf/2612.03348v1).

## Ordinary finite integrals

Each length counts edges. Use either free intervals F or periodic circles P, full weights on all included squares and probability Haar. Let $Z_A(t;\Sigma)$ denote the partition function with axis type A and length t, the other three directions forming the section $\Sigma$. Put
$$
 1+p(t;\Sigma)=\frac{Z_F(t;\Sigma)Z_P(t;\Sigma)}{Z_F(2t;\Sigma)}.
$$
At a fixed b suppose some integer $s\ge3$ satisfies
$$
 p(s;\Sigma)\le\rho,\quad 0<\rho\le1/100,\quad q=80\rho,
 \qquad\Sigma=(2s,2s,2s)\text{ of types FFF, FFP, FPP, PPP}.     \tag{12}
$$
Then in **every** free-box limit
$$
 0\le\mu W(R,T)\le \exp\{-RT\log(1/(16q^{16}))/(1024s^2)\}
 \quad(R,T\ge1).                                               \tag{13}
$$
The test involves only ordinary partition functions. At $b=0$ the ratios are one, giving strict examples by continuity near zero. The question here needs large b.

On a section use the transfer K of part 4 and its restriction to the scalar gauge-invariant space. The top eigenfunction is invariant by simplicity. The operator is trace class by the Gaussian feature representation with integrable squared feature norms. In an open direction the two ends have factors a. On a circle all but the final time links can be eliminated by temporal gauge, leaving the vertex Haar projection at the seam. Thus, writing $u_0=a/\langle a,\Omega\rangle$ and $r_i$ for nonleading normalized physical eigenvalues with unit eigenvectors $v_i$,
$$
 Z_P(t)=\lambda^t(1+R_t),\quad Z_F(t)=\lambda^t\langle a,\Omega\rangle^2(1+B_t),
 \qquad R_t=\sum_i r_i^t,\quad B_t=\sum_i|\langle u_0,v_i\rangle|^2r_i^t.
$$
In particular $p\ge R_t$ and $B_{2t}\le B_tR_t$, $R_{2t}\le R_t^2$. Suppress the t subscripts. The ratio gives $R+B\le p(1+RB)$, so $B\le(p-R)/(1-pR)\le p$ for $p<1$. When $p\le1/\sqrt3$,
$$
 p(2t)\le R^2+(1+R^2)RB\le p^2,
$$
since $R^3+pR(p+R)\le3p^3\le p$.

If the bound is x below one for all types on lengths $2t,d_2,d_3$ and permutations, extending that first length to $2vt$, $v\ge1$ with integral final length, costs at most
$$
 p(t;2vt,d_2,d_3)\le F_v(x)=[(1+x)(1+x^2)]^v-1 .
$$
Indeed, reading the log partition function L in the extended direction gives
$L_A(2vt)=L_A(2t)+(v-1)L_P(2t)-E_A$,
where
$E_A=\log[(1+S_A(2t))/(1+S_A(2vt))]+(v-1)\log(1+R_{2t})\ge0$
and $S_F=B,S_P=R$. In the signed sum for $\log(1+p)$ only the denominator error enters positively. Its rotated section has a free axis of length $2t$ and the unchanged $d_2,d_3$, so its tails at $2t$ are bounded by $x^2$. This adds at most $v\log(1+x^2)$ to $v\log(1+x)$.

Let $g=F_2$. The polynomial $g(g(g(x)))$ has nonnegative coefficients and vanishing constant. At $x=1/100$ its square is below $80x^2$ and $1/3$. At every dyadic multiple $t=2^j s$ this proves
$$
 p(t;\Sigma)\le q^{t/s}/80
 \quad\text{for all three lengths independently in }[2s,2t]. \tag{14}
$$
Enlarge the three ranges one at a time to $4t$, each rotated section being covered by the preceding range and permutations, and then double t by the squaring bound. For any fixed section with lengths at least $2s$, sending t to infinity gives $r_i\le q^{1/s}$. For arbitrary large integer t and lengths between $2s$ and $At$ with fixed $A\ge1$, start at the largest dyadic multiple of s at most t, extend up to three times with $v\le A$ where necessary, then use the eigenvalue bound for the remaining steps. This gives $R_t+B_t\le C_A q^{t/s}$.

## Identifying free limits

We spell out the dimension change in [6601, part 2](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/2-limits.md). For a fixed gauge-invariant local observable bounded by one and of thickness d, its insertion A into normalized transfer $M=K/\lambda$ satisfies $|Af|\le M^d|f|$ by integrating with positive weights. This includes multiplication at $d=0$. At free distances $l,r$ the expectation is
$\langle M^l u_0,A M^r u_0\rangle/(1+B_{l+d+r})$.
The cost of replacing it by $\langle M^l u_0,A\Omega\rangle$ is at most
$$
 B_{l+d+r}+\sqrt{1+B_{2(l+d+r-j)}}\sqrt{B_{2j}},
 \qquad j=\lfloor r/2\rfloor .
$$
The first term bounds denominator removal since the original expectation is bounded by one. For the second use the insertion inequality, move $r-j$ positive steps to the other side after taking moduli and use Cauchy–Schwarz against $|M^j u_0-\Omega|$.

Shorten a farthest face distance r by one. Both costs to the same replacement are $O(q^{r/(2s)})$ since all transverse lengths are at most $2r+O(1)$ and eventually at least $2s$. Trim until all eight distances equal their initial minimum. There are at most eight steps at each distance, giving a vanishing total error and by summability convergence of the centered expectations. To replace a centered free axis by a periodic one of length m with the same section, both ends in the free formula converge to the vacuum by the two B bounds. The periodic value $\operatorname{Tr}_{\rm phys}(AM^{m-d})/(1+R_m)$ has error at most $2R_{m-d}$ relative to the same vacuum. Successively replacing all four axes of free cubes with observation support within bounded distance of the center thus identifies every free limit with the periodic cube limit. This uses only (12).

## Growth in two transverse directions

On a periodic box twist every xy plaquette with base coordinates $x=y=0$ by multiplying its product inside the weight by $\omega=e^{2\pi i/3}$, at all z and w. Denote the ordinary and twisted sums by $Z,Z_*$ and set $z_*=\frac23(1-Z_*/Z)$. Transfer in x inserts a center transformation on a transverse slice, multiplying all y-links crossing one cut by $\omega$ or its inverse. This operation preserves spatial plaquettes and commutes with transfer and vertex averaging. The vacuum is fixed by positivity and simplicity. Complex conjugation pairs the two nontrivial sectors, so their total fraction of the ordinary trace is $z_*$. Interchange x and y for the other reading. Along z or w the twisted sum itself is a positive transfer trace with a changed spatial weight. Thus $0\le z_*<2/3$.

Put $u=2^j$, $n=32su$, $h=nu$, $a_*=q^{16}<1/32$ and denote the fraction on $(n,n,h,h)$ by $z_u$. Initially $z_1\le R_n(n,n,n)\le a_*^2/80$ by (14).

Quadruple one height h. With ordinary tail $r=R_{h/2}$ in this direction and respective leading eigenvalues $\lambda,\lambda_*$, positivity and $Z_*\le Z$ give
$$
 Z_*(h)\le\lambda_*^{h/2} Z_*(h/2)
 \le (\lambda_*\lambda)^{h/2}(1+r).
$$
Since $Z(h)\ge\lambda^h$, retaining the leading term of $Z_*(4h)$ yields
$$
 Z_*(4h)/Z(4h)\ge (1-3z_*/2)^8/(1+r)^9.
$$
Thus the new fraction is at most $8z_*+6r$. For the first height $r\le a_*^{u^2}/80$ by (14) at time $h/2$. For the second the already extended side costs $F_4(x)\le5x$ at $x=a_*^{u^2}/80$. After both extensions the fraction is at most $64z_u+a_*^{u^2}$.

Now double each of x and y. The unnormalized trace of the two nontrivial sectors after each doubling is at most the square of its previous value, since these are power sums of nonnegative eigenvalues. With $H=4h$,
$$
 z_{2u}\le(64z_u+a_*^{u^2})^4\,\frac{Z(n,n,H,H)^4}{Z(2n,2n,H,H)} .
$$
The log of the last factor is at most $4R_n(n,H,H)+2R_n(2n,H,H)$, by canceling the leading eigenvalues in each doubling. Both tails are bounded by $16u^2 a_*^{2u}/80$. Start with (14) at time n, and apply $F_{2u}$ twice. For $0\le x\le 4u a_*^{2u}/80$ we have $F_{2u}(x)\le4ux$ by $\log(1+x)+\log(1+x^2)\le x+x^2$ and $2u(x+x^2)<1/4$. Since $96u^2 a_*^{2u}/80<\log 2$ the factor is below two. It follows inductively that
$$
 z_u\le (16a_*)^{u^2}/1024 .
$$
Indeed the initial bound suffices, and after dividing the recurrence by $(16a_*)^{4u^2}$ the right side is at most $2(64/1024+16^{-u^2})^4\le1/1024$.

## From the center fraction to Wilson rectangles

On the $(n,n,h,h)$ torus take y as time. Write A for ordinary physical transfer and B for raw transfer acting componentwise on the equivariant matrix fields $F(gX)=g_o F(X)g_r^*$ with normalized matrix inner product, o and r separated by R in x. Multiplication by the straight transporter is an isometry I from the scalar space into this space. Temporal gauge with seam away from the two insertions and the trace at the seam give
$$
 Z\mathbb E W=\operatorname{Tr}(A^{n-T}I^*B^T I),
 \qquad
 \operatorname{Tr}B^n=9 Z\mathbb E(p_o\overline{p_r}),
$$
where p is the normalized complex trace around a y-circle. In the first identity the transporter insertions contract to the normalized rectangular trace with intervening equivariant transfer. In the second the seam gauge average projects onto equivariant fields and the character of the two endpoint actions is the product of the unnormalized trace and its conjugate at the opposite endpoint. Reversing orientations conjugates these expressions, which are real by charge conjugation. Positivity and trace Hölder give
$0\le\mathbb E W\le(\operatorname{Tr}B^n/Z)^{T/n}$ for $1\le T<n$.

Read the two p insertions in x. Multiplication by p has norm at most one and shifts the center sector cyclically by one. The adjoint shifts it back. Split the trace over starting sectors. For trace fractions $w_i$ at time n each term after division by Z is bounded by $w_i^{R/n}w_{i+1}^{1-R/n}$ up to cyclic orientation, by Hölder on the two stretches. Because one or both sectors are nontrivial this is at most $z_u^{R/n}$ when $R\le n/2$. Hence
$$
 0\le\mathbb E W\le27^{T/n} z_u^{RT/n^2}.
$$
For a fixed rectangle, change the two heights h back to n in turn. Each time the loop is a multiplication operator of norm at most one in that direction. The two expectations differ by at most $4R_n$ on their common section since $h\ge n$. The one remaining tall side, if present, costs at most one enlargement $F_{u/2}$ for $u\ge2$ from length $2n$, so the error vanishes by (14) and the preceding small-input estimate. Passing to periodic cubes and then using the free-limit identification with $u^2/n^2=1/(1024s^2)$ proves (13) for all fixed R,T with the same constants. The auxiliary restriction $R\le n/2$ holds eventually for every R.

## A scale obstruction for this test

There is a necessary price for (12). For all sufficiently large b,
$$
 (12)\quad\Longrightarrow\quad s\ \ge\ c\,b\sqrt{\log(1/(16q^{16}))}
 \ \ge\ c' b.                                                 \tag{15}
$$
This uses the periodic comparison in the proof, without assuming a priori that free and periodic states agree. First, even without (12), if some area upper bound with a finite prefactor holds in every free limit at b, its exponent is at most $C\log b/b^{5/4}$. Apply (11a) at $R=\lfloor c b^{1/4}/\log b\rfloor$ and let T tend to infinity to remove the prefactor. For (15) we can do better since (13) has unit prefactor and applies also in the periodic cube limit. There, for $m=\lfloor\epsilon b\rfloor$ with small absolute $\epsilon>0$, $\mu W(m,m)\ge1/2$. Thus $\log(1/(16q^{16}))m^2/(1024s^2)\le\log 2$.

For clarity here is a proof of the periodic input using [6476, sections 2.1–2.3](https://github.com/DTitovAI/physics-commons-research/blob/06e7961f77ff800e8ca07344651bb21c4c90e5ca/pc-141-ym-c5-coarse-band/2-rectangles.md) and [6601, Gaussian comparison](https://github.com/DTitovAI/physics-commons-research/blob/bacaf11391230fd2f0630803fa8375d856438906/pc-141-ym-c4-mixed-boundaries/3-paths.md). Work on periodic cubes of arbitrarily large side M, keeping all path pieces away from seams. Write $D(l,t)=6(1-\mathbb E W(l,t))$. It is the expected squared chord between two straight lines in temporal gauge over lag t.

For any positive average G of simple open paths with the same endpoints, lengths $\le 10 b$, write $p_e$ for link usage probability. Then
$$
 \mathbb E\|G(X_0)-G(X_t)\|_F^2\le (Ct/b)\sum p_e^2,\qquad t<M. \tag{16}
$$
For the lag factor expand the cross term by spectral decomposition, with physical transfer on the complementary arc and raw transfer between insertions. The terms have nonnegative weights proportional to squared matrix elements times $\lambda_i^{M-t}\lambda_j^t$. These powers are convex in integer t, including zero eigenvalues by the endpoint inequality. The expected squared norms at the ends agree by translation and gauge invariance. Hence the distance squared grows at most t times its one-step value.

For that step remove the factor $\exp(bX\cdot Y)$ from the density. The remaining symmetric kernel is positive semidefinite, since it sandwiches the remaining transfer power times the commuting gauge projection between the two half weights. Apply its positivity to the Gaussian vector
$\exp(\sqrt b X\cdot z-b\|X\|^2/2)[G(z/\sqrt b-X)-G(X)]$
in real standard Gaussian z, extending reversed edges by adjoints. In the inner product the two exponential factors restore the removed weight and shift z to mean $\sqrt b(X+Y)$. Each path uses independent edges once, so the shifted mean parts inside the brackets are opposite differences. Thus the one-step squared distance is bounded by the average variance of adding independent real entry noises of variance $1/b$ to G, by Cauchy–Schwarz. In a pair of paths integrate the unshared noises first. With j shared links, each remaining noisy product has variance $3[(1+6/b)^j-1]\le Cj/b$ by integrating each noisy matrix against its adjoint. The cross covariance has the same upper bound. The expected number of shared links is $\sum p_e^2$, proving (16).

For a straight path (16) gives $D(l,t)\le Clt/b$ for the lengths needed. Here are the detours used to improve this. For dyadic $d$ with $4(d-1)<l$ label $d^2$ paths by $0\le i,j<d$. At stage $k=1,2,4,\ldots,d/2$, advance $2k$ axial steps. Before step $i\bmod k$ (zero-based) in the first half, add k transverse y steps if bit k of i is set. Before step $j\bmod k$ in the second half do likewise in z for j. Initially the transverse offset at that stage is $(i\bmod k,j\bmod k)$. End at axial distance $2(d-1)$ with offsets i,j, follow the axial middle lane, and return by the reflected reversed construction. No edge repeats. Each stage has total usage $O(k)$ and individual probability at most $1/k^2$, since an axial edge reveals both residues and a transverse edge reveals one by its time within the stage and one by its other coordinate. The middle lanes are disjoint. Hence $\sum p_e^2\le C+l/d^2$.

Take d the largest dyadic at most $l/4$, using 1 for small l. Sorting the straight pieces of each path into the direct connector by adjacent perpendicular swaps costs $O(l/\sqrt b)$ in root mean square, by the initial rectangle bound. Indeed parallel pieces may retain their order and cancel as necessary, and each perpendicular pair of lengths u,v is swapped at most once for cost $C\sqrt{uv/b}$. The sum of the square roots of the piece lengths is $O(\sqrt l)$ by geometric growth. Comparing at both slices and using (16) yields $D(l,t)\le C(l^2+t)/b$.

Finally take $l=t=m$ and d comparable to $\sqrt m$ with $4(d-1)<m$. Sort only the two end constructions first, keeping the offsets at their inner ends. This costs $O(d/\sqrt b)$ in root mean square. Moving the resulting middle lane back costs at most two swaps between lengths at most d and at most m, each $O(\sqrt{(d^2+m)/b})$ by the improved estimate with the short side first. By (16) again, $D(m,m)\le Cm/b$. All paths obey the length cap and the transfer axes can be permuted on periodic cubes. Taking $\epsilon$ small and then passing to the limit proves the input for (15). No such axis permutation was applied to time-first limits in part 4.

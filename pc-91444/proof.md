# A positive limiting prefactor for an even displacement of a vacancy

Denis Titov · PC-91444

## Result

With the two projections in [PC-91444](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91444), along all even positive $d$,
$$
\lim_{d\to\infty}\sqrt d\,\det(I-(P_d-P_0)^2)^{1/2}\ \in\ (0,\infty).
$$
The problem asks only for existence and strict positivity. We give a determinant characterization in §7.

**Starting point.** X. Zhang and Z. Cui, [moving a vacancy, version 1f11560](https://github.com/DelicateNorman/vacancy-overlap/blob/1f115607a236a41abcb1bd60d3df3d414ca5122c/proof.pdf), [proposal #14215](https://github.com/OpenRSI-Foundation/physics-commons/issues/14215), obtain the exponent with a growing error in the logarithm and identify the leading spectral edge. We use their real sign convention, the one-core harmonic sequence and the two-core bounds in §§1–2. For clarity we justify these inputs below. Our step is to retain the singular part of an inverse on two finite intervals. Three localized operators have in total two bounded zero-energy modes. The small interaction of these modes fixes the power of the interval length in the determinant.

## Comparison with earlier work

Xinglang Zhang and Zhiqing Cui announced the same positive finite limit before this submission ([announcement on #14215](https://github.com/OpenRSI-Foundation/physics-commons/issues/14215#issuecomment-8201005125), 29 December 2026, 21:50 UTC). [Zhang and Cui’s prefactor proof](https://github.com/DelicateNorman/vacancy-overlap-prefactor/blob/e10fe4ece64cbd11550040326d7a034b084244b5/proof.md) therefore has priority for the announced conclusion. The proof here differs at the junction, using two bounded modes and their coupling in a finite-dimensional determinant. I make no claim of priority for the limit.

## 1. The lattice and the positive comparison

Use the signs of §1 of the cited note, multiplying coordinate $x$ by $(-1)^{\lfloor x/2\rfloor}$ and changing the signs again at odd sites outside $(0,d)$. Write $Q$ for the transformed difference. Put
$$
k_j(x,y)=1/[\pi(|x-j|+|y-j|)],\qquad A=Q+|d\rangle\langle d|.
$$
The diagonal of $Q$ is $1/2,-1/2$ at $0,d$, zero elsewhere. The only off-diagonal terms are the following and their transposes, for $x$ even and $y$ odd:
$$
 Q_{xy}=\begin{cases}
 k_0+k_d&0<y<d,\\
 k_0-k_d&y<0,\\
 k_d-k_0&y>d .
 \end{cases} \tag{1}
$$
Indeed the image term in $P_j$ is $-p(|x-j|+|y-j|)$ relative to the free projection. Substitution gives (1). These entries are nonnegative. Opposite exteriors do not couple. In either exterior the difference matrix before parity selection is positive trace class by the Laplace representation of $(1/(r+s)-1/(r+s+2d))/\pi$ for distances $r,s>0$ and summability of its diagonal. The rest has finite rank. Before sign conjugation, reflection about $d/2$ interchanges the projections. Thus
$$
 F_d=\det(I-Q),\qquad \operatorname{tr}Q=0 .
$$
Here the determinant is nonnegative by the projection bound.

$A$ is also a difference of projections since $P_d$ has the vacant site in its kernel. Interior nonzero eigenvalues of a trace class projection difference pair with their negatives by the anticommuting sum of the projections minus identity, whose square is one minus the difference squared. Thus $\operatorname{tr}A=1$ gives eigenvalue one. Absolute values and reflection symmetrization give a strictly positive symmetric harmonic vector $Aw=w$ by connectivity. A vector with $Qf=f$ would have to satisfy $Af=f$ and $f_d=0$, impossible since its absolute value would be harmonic as well. In particular $F_d>0$.

Here are details of the bounds we use from Zhang and Cui. Take $S=\sum_{|x-d/2|\le Bd}w_x$ for a sufficiently large fixed $B$. For $R_x=|x-d/2|>Bd$,
$$
 w_x\le CS/R_x+(Cd/R_x)\sum_{R_y>Bd} w_y/R_y .
$$
Use (1) with the difference in the same exterior. Summing after division by $R_x$ absorbs the tail term for large $B$, giving $w_x\le CS/R_x$. At central sites at distance $\ge\eta d$ from the two cores the same splitting gives $w_x\le C_{\eta,B} S/d$. The lower bound $c_B S/d$ throughout the central region follows by passing through the middle third. There every opposite-parity connection to the central region is at least $c_B/d$. First use the parity with the larger total weight, then the other parity on the middle third, then both throughout the central region.

Let $K$ have diagonal $1/2$ at zero only and opposite-parity entries $k_0$. With $c_j=4^{-j}\binom{2j}j$, put $u_0=2$, $u_x=c_{\lfloor|x|/2\rfloor}$ otherwise. Then $Ku=u$ by
$\sum_{m\ge0}c_m/(m+j+1/2)=\pi c_j$, from the beta integral. On $D=\{|x|\le r\}$, $r=\lfloor\eta d\rfloor$,
$$
 (I-A_D)u_D\asymp r^{-1/2},\qquad
 (I-A_D)w_D\asymp S/d .
$$
For the first, the omitted $K$ tail has this size uniformly and the perturbation costs $O(\sqrt r/d)$, so take $\eta$ small. For the second use the middle third below and the preceding central and tail bounds above. The first inequality gives a positive inverse by the weighted maximum norm. Rescale $w$ to $S=\sqrt d$. Comparing the two residuals and reflecting now gives
$$
 w_x\asymp(1+\min(|x|,|x-d|))^{-1/2}\quad(R_x\le Bd),
 \qquad w_x\le C\sqrt d/R_x\quad(R_x>Bd). \tag{2}
$$

## 2. Two reference intervals

Set $R=\lfloor d/4\rfloor$, $T=\log R$. At each core use the distances $2j-1,2j$ on both sides, $1\le j<R$. These are four channels, two parities and two directions. Embed each site in its channel as the normalized indicator of
$I_j=[\log j,\log(j+1))$. The outward channels continue for $j\ge R$. Keep the two cores as scalar coordinates. The unused $d-4R+3$ middle sites are additional scalar coordinates, padded to five by zeros. Operators on the lattice act by zero on the orthogonal complement of the embedded space.

On each four-channel interval $(0,T)$ take
$$
 B_T=J\,\operatorname{sech}(\pi\sqrt{-\partial^2_D}),\qquad
 J_{ab}=\tfrac12\mathbf1_{\{\text{opposite parities}\}} .
$$
Use the same notation for their direct sum, zero elsewhere. The boundary conditions are Dirichlet at both ends. $J$ has eigenvalues $1,-1,0,0$, with unit vector $e=(1,1,1,1)/2$ for $1$. Write $k(t)=1/(2\pi\cosh(t/2))$ with Fourier transform $\operatorname{sech}(\pi\xi)$. By odd periodic extension the scalar kernel is
$$
 \sum_{\ell\in\mathbb Z}\big[k(t-s+2\ell T)-k(t+s+2\ell T)\big].
$$
Each reference acts on the full interval space, including the functions orthogonal to the cell indicators. Only the embedded lattice operators are zero on that complement. These trace class reference operators have trace zero. On one arm their determinant for $I-B_T$ is
$$
 \prod_{j\ge1}\tanh^2(\pi^2 j/T)
 \sim (2T/\pi)e^{-T/4}. \tag{3}
$$
Indeed with $a=\pi^2/T$, the unsquared product is $P(2a)^2/P(4a)$, $P(x)=\prod_{j\ge1}(1-e^{-jx})$. Use the [Dedekind eta transformation](https://dlmf.nist.gov/23.18#E5) $P(x)=\sqrt{2\pi/x}\exp(x/24-\pi^2/(6x))P(4\pi^2/x)$.

We use a fixed space of three regions. Split each interval at $T/2$. The two core regions have coordinates $t$ measured from the cores, with their respective scalar sites. The junction region has two half-lines $s=T-t$ measured from the junction, one for each four-channel arm, plus the exterior continuations with $v=t-T\ge0$ in the two outward channels on each side, and the five middle coordinates. Extend all truncated half-lines to infinity by zero for operators. Let $W$ multiply by $\exp(-\epsilon t)$ on each core ray, by $\exp(-\epsilon s)$ or $\exp(-\epsilon v)$ at the junction, and by one on the scalars. A fixed sufficiently small $\epsilon>0$, for instance $1/100$, works.

## 3. Localized difference

On the split space set $D_T=W^{-1}(Q-B_T)W^{-1}$. We claim that for some $c>0$
$$
 D_T=D+O_{\rm HS}(e^{-cT}), \tag{4}
$$
where $D$ is the direct sum of three weighted differences. Here and below HS denotes Hilbert–Schmidt norm. The half-line reference $B$ on each of the four-channel rays has kernel $J[k(t-u)-k(t+u)]$ and is zero on the other coordinates. The three actual local operators $H$ in $D=W^{-1}(H-B)W^{-1}$ are as follows.

* At the first core use the exact infinite lattice $K$ of §1 embedded in cells $I_j$. At the second use $K-|0\rangle\langle0|$ in centered coordinates.
* At the junction use (1) with cores at 0 and 1. For the left arm the two spatial positions are $\pm e^{-s}/2$, for the right they are $1\pm e^{-s}/2$, with directions chosen accordingly. Continue only the outward positions by $s=-v$. If $r,r'$ are the two distances to the respective assigned cores, multiply (1) at these positions by $\sqrt{rr'}/2$ to obtain the kernel with logarithmic measure. Keep both parity channels and the rule for the odd argument. All five spare scalar coordinates have operator zero.

Here is a verification of (4), including the junction normalization. On a given arm the single-core term on cells $j,l$ between opposite parities is
$$
 \frac{1}{\pi(2j+2l+O(1))\sqrt{|I_j||I_l|}}
 =\tfrac12 k(t-u)+O((e^{-t}+e^{-u})e^{-|t-u|/2}).
$$
The correction due to the remote core for two positions on the same arm inside $(0,T)$ is bounded by $C e^{-(2T-t-u)/2}$. This also bounds all connections between different arms there, as the relevant denominators are $\gtrsim d$. For a core site the single-core row is $O(e^{-t/2})$ and the remote terms are $O(e^{t/2}/d)$. A connection from the interior to an exterior continuation is at most $Ce^{-(T-t+v)/2}$. For two sites on a continuation use the difference of reciprocals to get $Ce^{-(v+v')/2}$, and between distinct continuations the kernel is zero. A spare middle row has size $O(d^{-1/2}e^{-(T-t)/2})$ on the arms and $O(d^{-1/2}e^{-v/2})$ on the continuations, with entries $O(d^{-1})$ on other middle sites and cores. The reference images beyond the two end reflections are $O(e^{-T/2})$ uniformly for large $T$.

Thus after subtracting the direct kernel the two types of localized terms on the same arm are bounded by $C e^{-(t+u)/2}$ and $C e^{-(2T-t-u)/2}$. In the left and right halves respectively the distant type is exponentially small in weighted HS norm, and across the split both types are. In the junction half $j\ge c\sqrt R$, the distance divided by $d$ is $e^{t-T}/2$ up to relative $O(R^{-1/2})$, and $|I_j|^{-1/2}=\sqrt{d r/2}(1+O(R^{-1/2}))$. This gives precisely the stated junction rule. Each reciprocal with a sum of positive distances has the same relative accuracy. For a remote distance measured across the unit segment, the subtracted distance on an inward ray is at most $1/2+O(1/R)$, so the estimate persists. In an exterior difference combine the fractions first using their constant separation. These estimates, including cells cut by the splitting point, give (4) after integration. For example the unweighted error $O(R^{-1/2})$ on the bounded junction square costs at most $O(T e^{\epsilon T}R^{-1/2})$ there. The limiting junction direct term on a single arm is exactly $\tfrac12 k(s-s')$, so the weighted tail of the limiting difference also decays exponentially.

## 4. Inverse at the spectral edge

Write $G_T=(I-B_T)^{-1}$ on the physical space, $C_T=W G_T W$ extended by zero. On each four-channel half-line let $G$ be identity plus the following inverse corrections in the $+1,-1$ channels. In the positive channel use
$$
 \beta\min(t,u)+g_+(t-u)-g_+(t+u),\qquad \beta=2/\pi^2 ,
$$
and in the negative channel just $g_-(t-u)-g_-(t+u)$. Here $g_\pm$ are inverse Fourier transforms of
$$
  \frac1{\cosh(\pi\xi)-1}-\frac{\beta}{\xi^2},
  \qquad -\frac1{\cosh(\pi\xi)+1}
$$
respectively. They decay exponentially by a contour shift, since the removable singularity is filled in and both symbols are integrable on the lines $\operatorname{Im}\xi=\pm1/2$. Elsewhere $G$ is identity. The formula acts on exponentially localized $L^2$ sources and yields bounded tails modulo exponentially localized $L^2$ errors. It solves $(I-B)Gf=f$ by odd extension, or by the finite-interval inverse below and passage to the limit. For example restrict a localized source to $[0,T]$. The pole kernel is bounded by $\beta\min(t,u)$ and the regular image kernels have uniformly bounded row $L^1$ and $L^2$ norms. Hence the inverse applied to the source is the source plus a uniformly bounded correction. On compact subintervals the correction converges by dominated convergence. The same bounds allow the reference kernel to act before taking this limit, with exponentially small tails for fixed output distance.

Put $C=WGW$. For arm $i$ let $l_i$ equal $tWe$ on its core half-line, $-sWe$ on its junction half-line, zero elsewhere. Then
$$
 C_T=C-\frac{\beta}{T}\sum_{i=1}^2 |l_i\rangle\langle l_i|+O_{\rm op}(e^{-cT}). \tag{5}
$$
In fact $C_T-W^2\Pi_T$ has the same expansion with $C-W^2$ and HS remainder, where $\Pi_T$ retains just the physical intervals and the extra coordinates. To see this, use the Dirichlet sine series. In the positive channel the inverse correction multiplier is $1/(\cosh(\pi\xi)-1)$. The pole contributes exactly $\beta(\min(t,u)-tu/T)$. At opposite ends this is $\beta ts/T$ in distances from those ends. The remaining terms are the odd images of $g_\pm$. Images across the split are exponentially small after weighting, as are the missing half-line tails. For the identity term $\|(I-\Pi_T)W^2\|\le e^{-\epsilon T}$. These observations yield both assertions without asserting HS convergence of multiplication operators.

## 5. The null spaces of the isolated regions

We determine $\ker(I-CD)$. For a vector $v$ in this kernel put $f=WDv$ and $h=G f$. Then $v=Wh$, $(I-H)h=0$. Along every arm
$$
 h(t)=a e+\text{an exponentially weighted }L^2\text{ remainder},\qquad
 a=\beta\int_0^\infty t\, e^* f(t)\,dt. \tag{6}
$$
Here the remainder belongs to $L^2$ after multiplication by $e^{c't}$ for small $c'>0$. On an exterior continuation only the remainder occurs. The kernel bounds of §3 imply that any such solution is bounded, since the direct convolution has uniformly bounded row $L^1$ and $L^2$ norms and the corrections have uniformly bounded row $L^2$ norms. Conversely every bounded harmonic $h$ for these three operators belongs to this construction. Indeed $f=(H-B)h$ is localized, and $h-Gf$ is bounded and $B$-harmonic. Its odd extension on each ray solves convolution by $Jk$ on the line. Fourier transformation in tempered distributions gives zero in the negative and zero channels and support only at frequency zero in the positive channel. A bounded polynomial that is odd is zero. On the other coordinates $B=0$. This proves the converse and (6).

At the first core $u$ of §1 in the embedded coordinates is a bounded strictly positive harmonic function. Its four cell values after normalization tend to the same positive constant by Stirling. At the junction there is also a bounded positive harmonic function with nonzero limits down **both** arms. For this use the vector (2) for $A$ in the cell embedding. Its values are bounded above uniformly, bounded below by a positive constant throughout the two inward and two outward channels of each finite arm, and $O(e^{-v/2})$ down each continuation. These statements follow by dividing by $\sqrt{|I_j|}$. Take a weak-star limit in $L^\infty$ on the junction rays. On every bounded junction interval the kernels converge locally as in §3, and integration against fixed compactly supported tests passes to the limit by the exponential row tails there. Contributions of the distant cores and middle sites vanish. Thus the limit solves the junction equation and retains the lower bounds on all four-channel rays. Positivity holds also on every continuation by (1) and its coupling to the interior. Spare scalar coordinates are set to zero. Equation (6) now implies the claimed positive limiting coefficients.

For precision, the bounded harmonic space on each of these positive regions is one-dimensional. Denote the positive solution by $b$ and any bounded solution by $h$. Take a cutoff $\chi$ equal to one on scalar sites, on continuations and up to distance $L$ on every half-line, linear down to zero by $2L$, with $L$ tending to infinity. On continuations $h$ decays by the equation, so $\chi h$ is in $L^2$. Symmetry and harmonicity give
$$
 \langle\chi h,(I-H)\chi h\rangle
 =\tfrac12\iint H(x,y)\operatorname{Re}(\bar h_x h_y)(\chi_x-\chi_y)^2
 =O(1/L).
$$
For the direct convolution use $\int|\chi(t+z)-\chi(t)|^2dt\le z^2/L$ with constant extension to the left. The remaining terms have exponential localization by §3 including the reflected kernel. In the lattice core this calculation can be made on the embedded cells. Its left side is also
$$
 \tfrac12\iint H(x,y)b_x b_y
   |\chi_x h_x/b_x-\chi_y h_y/b_y|^2
$$
by $Hb=b$. Omit spare zero coordinates. The formula follows by expansion with the squared terms integrable by harmonicity. Fatou's lemma and connectivity give proportionality. Connectivity for the junction follows since all interior positions of opposite parity couple and each exterior position couples to the interior of opposite parity. At the second core use the same cutoff calculation for $H=K-|0\rangle\langle0|$. The left side equals the positive ground-state form for $K$ plus $|h_0|^2$. This forces $h=0$. These arguments use boundedness only, with no normalizability requirement on the infinite arms.

Consequently the kernel has dimension two. One basis vector has nonzero tail at the first core only. The other has both junction tails nonzero and zero core tails. In particular the two linear functionals $v\mapsto\langle l_i,Dv\rangle$ separate this kernel by (6).

## 6. Determinant at the two small directions

Let $M_T=I-C_T D_T$, $M=I-CD$. The operators are Fredholm of index zero. For finite $T$, cyclicity of the determinant gives
$$
 \det M_T=\det(I-Q)/\det(I-B_T). \tag{7}
$$
One minor trace issue is worth detailing. $D_T$ is trace class at each fixed $T$. Only the infinite exterior part could obstruct this. Its positive Laplace matrix before parity selection has diagonal $O(d/r^2)$, summable even with the weight $W^{-2}=O((r/d)^{2\epsilon})$ there. Projection onto either parity and restriction preserve trace class. The terms coupling to finitely many embedded sites have finite rank and weighted square-integrable rows. Thus one can cycle the bounded factors $W$ and $G_T$ against $D_T$ and use $W D_T W=Q-B_T$. Furthermore,
$$
 \operatorname{tr}(C_T D_T)
 =\operatorname{tr}(Q-B_T)+
   \operatorname{tr}\big((C_T-W^2\Pi_T)D_T\big)
 \ \longrightarrow\ \tau=\operatorname{tr}\big((C-W^2)D\big).
$$
The first trace vanishes and the second is a product of two HS factors. In particular no uncomputed divergent trace enters (7).

By (4)–(5), in HS norm for the differences,
$$
 M_T=M+T^{-1}E+o(T^{-1}),\qquad
 E=\beta\sum_i |l_i\rangle\langle l_i|D .
$$
A basis $v_1,v_2$ of $\ker M$ gives a basis $Dv_1,Dv_2$ of $\ker M^*$, by self-adjointness of $C,D$ and injectivity of $D$ there. The matrix $(\langle Dv_j,E v_k\rangle)_{jk}$ is positive definite by the last conclusion of §5. Thus the map from kernel to cokernel induced by $E$ is invertible.

Here is an explicit argument for the determinant order even if $M$ is nonnormal. Choose a rank-two map $J_0$ that is an isometry from $\ker M$ onto $\ker M^*$ and zero on its orthogonal complement in the domain. This finite-rank map $J_0$ is separate from the channel matrix $J$. Then $L=M+J_0$ is invertible. The same holds for $L_T=M_T+J_0$ for large $T$. We have
$$
 \det L_T\longrightarrow
 B_0=\det{}_2 L\ \exp(\operatorname{tr}J_0-\tau)\ne0
$$
by HS continuity of the regularized determinant $\det_2(I+X)=\det((I+X)e^{-X})$. This identity and continuity follow from the trace-norm convergent power series starting at $X^2$. Now $\det M_T=\det L_T\,\det(I-J_0L_T^{-1})$. The last determinant reduces to $\ker M^*$. On that space the operator inside it is
$$
 T^{-1}\,P_{\ker M^*} E (J_0|_{\ker M})^{-1}+o(T^{-1}),
$$
since $J_0 L^{-1}=P_{\ker M^*}$. Its leading two-dimensional determinant $B_1$ is nonzero by transversality.

## 7. Conclusion

We have $T^2\det M_T\to B_0 B_1\ne0$. Combining (3) for two arms with (7) and $\sqrt d\,e^{-T/2}\to2$ gives
$$
 \boxed{\displaystyle \lim_{d\to\infty,\ d\ {\rm even}}\sqrt d\,F_d
           =\frac8{\pi^2} B_0 B_1\in(0,\infty).}
$$
Strict positivity follows from the nonzero limit and $F_d>0$. The limiting local operators do not depend on $d\bmod4$. No extension to odd displacements is used.

### Numerical checks and their scope

The [checks](check.py) compare (1) against the original two image projections. They test the reference product, the pole subtraction and the cross-end term of the inverse. For an additional diagnostic, eliminate odd sites by the Schur complement (their diagonal in $I-Q$ is one). Keep both exterior parities through pair index 32, then apply discrete Gaussian quadrature on blocks $j=N+1,\ldots,2N$ with $N=32,64,\ldots$. The centered Jacobi matrix has off-diagonals $\ell\sqrt{(N^2-\ell^2)/(4\ell^2-1)}/2$, and the block center is $(3N+1)/2$. A direct compression checks the first block independently. Varying both the number of blocks and quadrature order gives the two columns in [check.txt](check.txt). These computations indicate a scaled overlap around 0.276 for $d=512,514$. They do not give certified bounds for the infinite determinant or its limiting value. The limiting assertion follows from the estimates above.

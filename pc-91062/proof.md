# Finite bounds at the half-volume elastic corner (partial result)

## 1. Bounds and a limit representation

For [PC-91062](https://github.com/OpenRSI-Foundation/physics-commons/issues/9414) take $h=I/\sqrt3$, $P=h\otimes h$, $D=I_V-P$ on the Frobenius space $V=\mathrm{Sym}(3)$. The soft and hard stiffnesses are $C_1=3P+2D$, $C_2=2 C_1$. Their fractions are exactly equal. Write $T(t)=(72/17)P+2tD$. The sought number is the largest $t$ for which $T(t)$ lies in the periodic effective closure.

**Iterated limit representation without a certified truncation error.** Use the rational table $r_{jN}$ defined by (6)–(9) below, $j\ge1$, $N\ge2$. Start $b_{j1}=7/5$ and compute $b_{jN}=\max(b_{j,N-1},r_{jN})$. Then
$$
 \boxed{\displaystyle
 B_j=\frac75+\sum_{N=2}^{\infty}(b_{jN}-b_{j,N-1}),\qquad
 M=B_1-\sum_{j=1}^{\infty}(B_j-B_{j+1}).}                           \tag{1}
$$
All differences being summed are nonnegative. The indicated nesting matters. Every $B_j$ is a universal upper bound. Section 7 gives a matching sequence of half-volume periodic cells and proves convergence in all tensor entries. The finite entries of the formula use binomial coefficients, polynomial arithmetic, Fourier constant terms, ball monomials and scalar root comparisons. There is no support function of an unknown set, cell equation or optimization over shapes in the table.

No convergence modulus is established for either limit. In particular, $b_{jN}$ is not a certified upper bound for $M$. The finite estimates claimed as the partial result are
$$
 \boxed{\displaystyle
 \frac75\le M <\frac{1493}{1064}-\frac{20}{361\cdot625^2}.}           \tag{2}
$$
We do not identify $M$ with either end of (2). The later [u9lyfish’s subsequent review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15537#issuecomment-8236693658) reports tighter bounds using additional constructions and constraints. Those refinements belong to the reviewer and are outside the claim here. No finite laminate is asserted to attain the maximum.

The benchmark is the [proposal by X. Zhang and Z. Cui](https://github.com/DelicateNorman/elastic-corner/blob/12de8caf7360aa2420027d231cb4bee00e56cc3a/proof.md), denoted ZC, and [Y. Ma's subsequent submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/12553). ZC obtained $56925/40672$ below and subtracted $1/(2\cdot10^9)$ from the comparison corner above. Ma raised the lower estimate to $1.3999008064651205$. We retain the ZC seed but replace the fixed large axis steps by an infinitesimal rotation mixture. We sharpen the ZC mixed-minor obstruction by a sixth-moment estimate. The independent balanced-moment formula treats all geometries, including nonlaminates.

## 2. A loss tending to zero gives the exact attainable value $7/5$

We use periodic separation of scales for finite laminates as in ZC §§10–11. In particular a laminate of two tensors in the closure with the same fractions again belongs to the closure. This follows by tiling interiors of macroscopic layers with fine complete cells and filling the remainder to the exact fractions. The interfaces and cell-boundary strips can have volume tending to zero. Cut off the small periodic displacement correctors in the strips and use the corresponding complementary stress trials for the reverse inequality. For the latter, mean-zero divergence-free oscillations admit periodic divergence potentials with antisymmetry in the derivative indices by Fourier expansion. One may use a double curl of a symmetric potential to preserve symmetry, with the potential scaled by the squared fine period. First send the fine period to zero at fixed cutoff width, then the strip width to zero. Approximating closure elements and continuity of the finite-layer formula give the assertion. Each finite tree uses only finitely many scale limits.

The cubic seed has eigenvalues $a=72/17$, $x_0=23/8$, $y_0=11/4$ on scalar, trace-free diagonal, and off-diagonal strains respectively. To recall its verification, start from phase 2 and laminate successively with fresh phase 1 normal to the three axes, keeping fractions $5/6,4/5,3/4$. For $V_n v=\mathrm{sym}(v\otimes n)$, eliminating the jump in strain in a layer pair gives
$$
 f(C_{\rm new}-C_1)^{-1}=(C_{\rm old}-C_1)^{-1}+(1-f)\Gamma(n),
 \quad\Gamma(n)=V_n(V_n^*C_1V_n)^{-1}V_n^* .
$$
Indeed the correction subtracted from the arithmetic mean is $f(1-f)\Delta V_n[V_n^*((1-f)C_{\rm old}+fC_1)V_n]^{-1}V_n^*\Delta$, $\Delta=C_{\rm old}-C_1$. Invert to get the displayed identity. The fractions multiply to $1/2$ and the three weighted increments are $1/6$ each. The average of the three $\Gamma$ is $1/7$ on diagonals and $1/3$ on off-diagonals since the normal acoustic eigenvalue is $7/3$ and the transverse ones are 1. This gives the stated seed.

For cubic input $(a,x,y)$ form three separate copies, one per axis. In copy $i$ mix a fraction $\tau$ of the input rotated by $\pi/4$ about $i$ with the original, using normal $i$. This swaps only the normalized in-plane diagonal difference and in-plane shear, up to signs. Both modes have zero traction on $i$. Thus a constant strain is minimizing. With $p_i,s_i$ the two unit modes in this order, each output is
$$
 A_i=C+\tau(x-y)(s_i\otimes s_i-p_i\otimes p_i).
$$
Mix these outputs equally by two ordinary laminations, for instance first the first two equally and then the third with weight $1/3$, both normal to the third axis. The three planar diagonal-difference projectors sum to $3/2$ times the diagonal deviator projector. The shear projectors sum to the off-diagonal one. Hence their mean $\bar A$ is cubic with
$$
 x'=x-\tau(x-y)/2,\qquad y'=y+\tau(x-y)/3,\qquad a'=a .
$$
Let $m_0=11/4$. On the ideal recursion all eigenvalues stay at least $m_0$ and $2x+3y=14$. For the actual mixing output $G$ of one step on an ideal input,
$$
 (1+4\tau^2(x-y)^2/m_0^2)^{-1}\bar A\le G\le\bar A.                 \tag{3}
$$
Use constant strain and constant stress at the two nodes. In $\frac13\sum A_i^{-1}$ the linear deviations from $\bar A^{-1}$ cancel. The exact remainders are $\bar A^{-1}D_i A_i^{-1}D_i\bar A^{-1}$ with $D_i=A_i-\bar A$ of norm at most $2\tau|x-y|$, proving (3).

Repeat the rotation and layer operations on the actual output, which may lack cubic symmetry. The operations are monotone and positively homogeneous in the common input by energy minimization. Therefore the ideal recurrence still bounds this iteration above, and the ideal recurrence multiplied by the product of the lower factors bounds it below, by induction. With $\rho=1-5\tau/6$ the ideal split is $\rho^k(x_0-y_0)$ at step $k$. The product is at least
$$
 \exp[-4\tau^2(x_0-y_0)^2/(m_0^2(1-\rho^2))].
$$
Take $\tau=1/l$ and $l^2$ steps, then $l\to\infty$. The product tends to one and the split to zero. The limit is $T(7/5)$. In fact a uniform hydrostatic strain stays exact in every mixing of copies of the seed. This argument, also applicable to a cubic single crystal in PC-91524, achieves the entire deviatoric arithmetic mean of the seed.
## 3. Improved universal finite upper bound

This section imports three specific identities from ZC §§3–9. We state their hypotheses and normalizations so the change in the proof is visible. In any sequence of half-volume cells tending to $T(t)$ let $\chi$ indicate phase 2 and $u=\chi-1/2$. At nonzero reciprocal modes set $\widehat H=n^{\otimes2}\widehat u$ and $\widehat Q=n^{\otimes4}\widehat u$, $n$ the unit wave direction, with zero means. Let $A=H-uI/3$ and let $B$ be the fully trace-free part of $Q$. All norms below use all tensor indices and normalized cell measure. Write
$$
 \alpha=\|\chi A\|_2,\qquad \beta=\|(1-\chi)B\|_2,\quad
 L_3=A_{ij}A_{kl}B_{ijkl},\qquad P_3=A_{ij}B_{iabc}B_{jabc}.
$$

* By ZC (2), $\alpha\to0$. Under mean strain $I/3$, minimizing the trace part gives $z_0=1-(6/17)u$ and energy $24/17$. The nonnegative remainders control the trace error, transverse field and hard-phase deviatoric strain in $L^2$. This is the sole use of the extremal bulk in their argument.
* By ZC (3), (5)–(7), Parseval gives $\langle |A|^2\rangle=1/6$ and $\langle |B|^2\rangle=2/35$. The mixed determinants of the periodic Hessians $H,Q_{\cdot\cdot ab}$ have zero mean. Their contraction gives
$$
 0=\frac4{245}(\alpha^2-1/12)-\frac13(1/35-\beta^2)
       -\frac27\langle L_3\rangle+2\langle P_3\rangle.               \tag{4}
$$
* For every subsequential limit $\beta_*$, ZC (9)–(10) give
$$
 t\le1493/1064-(20/361)\beta_*^2 .
$$
Their five compatible trials use $E+s[a(HE+EH)+bQ:E]$ for unit deviators $E$, $b=-140/103$, $a=3/2-b/5$, $s=-103/266$. Thus the coefficient of the squared soft-phase norm is $s^2 b^2/5=20/361$. Isotropy is used only in the limit of the summed responses.

**New estimate.** Keep the ZC bound $\|A\|_4\le5/2$. We need the uniform bounds $\|A\|_6\le16/3$, $\|B\|_6\le114$. To prove them, let $T_\theta$ have symbol $-i\,\mathrm{sign}(k\cdot\theta)$ for nonzero $k$ and zero at zero. Ignore the null set of directions perpendicular to a reciprocal vector. For mean-zero real trigonometric polynomials $v$ set $w=T_\theta v$. The mean of $(v+iw)^6$ is zero by its strict half-space support. Thus
$$
 \langle w^6\rangle=\langle v^6-15v^4w^2+15v^2w^4\rangle .
$$
By Hölder the ratio $x=\|w\|_6/\|v\|_6$ for nonzero input satisfies $x^6\le1+15x^4$, so $x<4$. This extends by density and applies to arrays by taking scalar products with a standard Gaussian and averaging sixth powers. For our binary input, the fourth-power identity gives $\langle(T_\theta u)^4\rangle=5/16$ since $u^2=1/4$ and $\|T_\theta u\|_2^2=1/4$. The sixth identity now gives $61/64$.

For the vector multiplier $\mathcal R$ of symbol $-in$ use $\mathcal R v=2\int\theta T_\theta v\,d\theta$ with uniform probability on the sphere. Bessel's inequality on $\sqrt3\theta_i$ bounds the pointwise squared norm by $(4/3)\int|T_\theta v|^2\,d\theta$ also for arrays. Raise to the third power and use Jensen. On the first application to $u$ the sixth moment of the directional output is below one. On each later application the directional norm costs at most four. Since $H=-\mathcal R^2u$ and $Q=\mathcal R^4u$, orthogonal projections yield the claimed bounds by $(4/3)4=16/3$ and $(4/3)^2 4^3<114$.

The hard-phase contributions to both cubic averages go to zero by $\alpha\to0$ and uniform fourth moments. In the soft phase Cauchy–Schwarz gives $|\langle(1-\chi)L_3\rangle|\le(25/4)\beta$. For the other term interpolate at $12/5$,
$$
 |\langle(1-\chi)P_3\rangle|
 \le\|A\|_6\|(1-\chi)B\|_{12/5}^2
 \le(16/3)\sqrt{114}\,\beta^{3/2}.
$$
Thus (4) implies
$$
 8/735\le\beta_*^2/3+(25/14)\beta_*+114\beta_*^{3/2} .              \tag{5}
$$
Here $2(16/3)\sqrt{114}<114$. At $1/625$ the right side is strictly smaller than $8/735$. Hence $\beta_*>1/625$. This proves the upper part of (2), including for a maximizing limit since the isotropic slice is compact. It strengthens the ZC separation without changing the comparison point.
## 4. A target penalty that tests all six columns

We now derive (1) without using the finite upper estimate. Let $t\in[1,2]$, a range containing every admissible shear by the constant lower and upper material bounds. For a fixed orthonormal basis $e_i$ of $V$, $i=1,\ldots,6$, let $X=(E_i,S_i)_i$ contain six compatible strains of means $e_i$ and six symmetric divergence-free stresses of means $T(t)e_i$. Denote their mean array by $Y(t)$. For phase $r=1,2$ set
$$
 w_r(X)=\sum_i(E_i:C_r E_i+S_i:C_r^{-1} S_i-2 E_i:S_i).
$$
This is a sum of squares, bounded by $7|X|^2$. Let $f(X)$ denote the least integral using the first cost on half the cell and the second on its complement. The same partition serves all columns. It assigns phase 2 to the lower half of the scalar differences $w_2-w_1$ with ties split as needed. Swapping any excess higher differences for lower ones proves optimality, or subtract a median from the difference in the integral. The cell is nonatomic. On a common domain
$$
 |f(X)-f(X')|\le 7(\|X\|_2+\|X'\|_2)\|X-X'\|_2
$$
by using each partition for both arguments.

For any fixed partition of effective tensor $A$, the minimum joint cost at the given means is
$$
 D(A,t)=\mathrm{Tr}\big((A-T(t)) A^{-1}(A-T(t))\big)
 \ \ge\ \|A-T(t)\|_{\rm HS}^2/6 .
$$
Indeed $\langle E_i:S_i\rangle=e_i:T(t)e_i$ by orthogonality. The minimizing strain of mean $F$ generates a divergence-free stress of mean $AF$. For prescribed stress mean $G$, use $F=A^{-1}G$. A zero-mean solenoidal perturbation of this stress has zero complementary cross term by integration by parts. This gives the complementary minimum and proves the formula. All eigenvalues of $A$ lie in $[2,6]$.

For the proof only, consider the maximum $V_j$ of $t-jD(A,t)$ over the compact closure and $[1,2]$. Equivalently this is the supremum of $t-j f(X)$ over all admissible fields, $t$ and lattices, since the two optimizations are in the same direction. We have $2\ge V_j\ge M\ge7/5$, and $V_j$ decreases to $M$. Indeed at maximizers $D\le1/j$. Compactness makes every accumulation pair feasible in the limit, so the limit of the maxima cannot exceed $M$. This argument penalizes distance to the **whole isotropic tensor at the fixed bulk**. A penalty only for a trace could leave unwanted anisotropy.

### The coefficient ball

We may impose $\|X-Y(t)\|_2\le32$. In fact the integrated cross term is fixed and the remaining quadratic terms of the constant trial are at most $6\cdot6+(1/2)\cdot6\cdot36=144$. Outside the ball they exceed $32^2/6$. Also $|Y|\le24$.

Use the unit torus and take one representative from each pair of nonzero opposite integer frequencies with $\|k\|_\infty\le N$. For each strain use an orthonormal basis of $\{\mathrm{sym}(k\otimes v)\}$ and for each stress an orthonormal basis of its orthogonal complement $\{S:Sk=0\}$. Use fixed coordinate order and Gram–Schmidt, discarding zero vectors. Multiply each generator in its own slot by $\sqrt2\cos(2\pi k\cdot z)$ and $\sqrt2\sin(2\pi k\cdot z)$. Write $F_c$ for the resulting linear combination. Put
$$
 \begin{split}
 d&=36((2N+1)^3-1),\qquad c\in\mathbb R^d,\quad |c|\le32,\\
 X&=Y(t)+F_c,\qquad
 U=7(24+32\sqrt{2d})^2,\qquad k_0=m=N^{10}.
 \end{split}                                                       \tag{6}
$$
Parseval gives $\|F_c\|_2=|c|$ and $0\le w_r\le U$ everywhere.

These cutoffs exhaust the supremum for each fixed $j$. First truncate any trial on its own lattice in $L^2$. If the reciprocal basis is $R$, approximate it by nonsingular integer matrices $Q_l$ divided by $l$ by rounding $lR$. Move each index $k$ to $Q_l k$ on the unit torus. With unchanged amplitudes this retains the joint distribution of fields, by preservation of Haar probability under $z\mapsto Q_l^T z$. The half-volume cost depends only on that distribution, also when there are ties. Project the amplitudes into the required subspaces of the new directions. These projections have constant rank and depend continuously on direction. For the finite list the changes tend to zero in $L^2$ and do not increase the coefficient norm. Use continuity of $f$. Each transformed list lies within a finite cutoff. Thus no common period lattice was assumed in the upper bound.

## 5. A polynomial rule for exact half-volume sorting

The following finite operations are the substance of the table. Write $\mathrm{CT}$ for spatial constant Fourier term (multiply Laurent polynomials and retain frequency zero). With (6), put
$$
 z_*=\frac12+\frac{w_2(X)-w_1(X)}{2U},\qquad
 p_\ell=\mathrm{CT}\sum_{i=0}^{\ell-1}\binom{k_0}{i}z_*^i(1-z_*)^{k_0-i},
 \quad 1\le\ell\le k_0 .
$$
Compute the polynomial
$$
 F_N=\mathrm{CT}\,w_1+U\left[
 -\frac12+\frac{1}{m k_0}\sum_{\ell=1}^{k_0}\sum_{i=0}^{m-1}
 (m-i)\binom{2m}{i}p_\ell^i(1-p_\ell)^{2m-i}\right]+U/N^5 .             \tag{7}
$$
It satisfies
$$
 0\le F_N-f(X)\le U(2/N^5+1/(2\sqrt{2m})),\qquad 0\le F_N\le3U.
$$
Here $F_N$ is a scalar polynomial, distinct from the field $F_c$.

**Proof.** Sample $2m$ independent uniform positions and pay the mean of the first costs plus $1/(2m)$ times the sum of the $m$ smallest differences. Its expectation is at least $f(X)$ because subtracting a fixed population median from every difference leaves an unrestricted pointwise selector lower bound with the exact median contribution restored. More explicitly, for median $s$, the sampled selected mean difference is at least $s/2+\mathrm{mean}\min(0,w_2-w_1-s)$. The expectation of this expression is the population optimum for the difference. For the reverse bound select by an optimal population partition. The count has distribution $\mathrm{Bin}(2m,1/2)$. Correct its deviation from $m$ by flipping that many choices, each costing at most $U/(2m)$. The expected excess is at most $U/(2\sqrt{2m})$.

At each sampled position independently replace the difference by $U(2I/k_0-1)$ for $I\sim\mathrm{Bin}(k_0,z_*)$. The absolute change in the optimum is at most the mean absolute change of all entries, of expectation at most $U/\sqrt{k_0}$. The probability $I<\ell$ is $p_\ell$. The number among the smallest $m$ with $I\ge\ell$ is $(m-X_\ell)_+$ where $X_\ell\sim\mathrm{Bin}(2m,p_\ell)$. Summing these counts gives exactly the double sum in (7). The final $U/N^5$ makes the approximation one-sided. The bound by $3U$ follows also from the range of the rounded differences. All probability here evaluates polynomials. No random draws are used in the answer. Since $U=O(N^3)$ the uniform excess vanishes.
## 6. Evaluation by moments

For polynomials in $t=1+u$ and $c$ use the linear functional $\mathcal L$ which kills every monomial odd in any $c_i$ and takes the values
$$
 {\cal L}(u^l c^{2\alpha})=
 \frac{32^{2|\alpha|}}{l+1}
 \frac{\prod_i (2\alpha_i-1)!!}{\prod_{s=1}^{|\alpha|}(d+2s)} .        \tag{8}
$$
Here $(-1)!!=1$ and empty products equal one. This is uniform probability on the interval times the ball, by radial integration and the even Gaussian moments divided by the moments of the radius. Set
$$
 \begin{split}
 q&=N^9,\qquad Z=1+3jU,\qquad P_{jN}=1-\frac{2-t+jF_N}{Z},\\
 v_{jN}&=2-Z\left(1-({\cal L}P_{jN}^q)^{1/q}\right),\\
 r_{jN}&=2^{-N}\lfloor 2^N v_{jN}\rfloor .
 \end{split}                                                       \tag{9}
$$
All coefficients in these instructions are real algebraic, using the usual coordinate basis of symmetric matrices with normalized shears. In particular the rounding comparisons are exact even on equality. The only spatial functional, $\mathrm{CT}$, was specified above. These formulas determine the rational table without constructing or enumerating any partition.

We have $0\le P_{jN}\le1$ and $r_{jN}\le v_{jN}\le V_j$. For convergence at fixed $j$, let $T_{jN}^*$ be the best value of $t-j f(X)$ in (6). Contract the interval times ball toward a best pair by ratio $\delta=N^{-4}$. This image has relative mass $\delta^{d+1}$. There the field changes by at most $(64+2\sqrt5)\delta$ in $L^2$, and $|t-t_*|\le\delta$. Since $\|X\|_2\le56$, the true objective drops by at most
$$
 [1+784j(64+2\sqrt5)]\delta .
$$
The polynomial substitution adds at most $jU(2/N^5+1/(2\sqrt{2m}))$. The root of the moment dominates $\delta^{(d+1)/q}$ times the smallest $P_{jN}$ on the image, costing at most $Z(d+1)4\log(N)/q$ in value. Adding $2^{-N}$ gives an explicit upper bound for $T_{jN}^*-r_{jN}$ tending to zero. Section 4 gives $T_{jN}^*\to V_j$, hence $B_j=V_j$ in (1). In particular **every** admissible effective shear is at most **every** $B_j$.

## 7. Recovery, including cross terms and exact fractions

For $j=1,2,\ldots$ take the least $N\ge2$ with $r_{jN}>B_j-1/j$. This specifies the index by the series (1), with no assertion of a computable tail bound. One can equivalently take the first $N$ with $r_{jN}>M-1/j$. The existence of each index follows from Section 6.

The following finite construction applies to **any** $j,N$. Starting with the moment in (9), condition on $u$, then on successive coordinates of $c$. Each conditional expectation of $P_{jN}^q$ as a function of the next coordinate is a polynomial. For the remaining coordinates (8) uses their remaining dimension and the squared radius $32^2-\sum c_i^2$ after fixing coordinates. Pick the least interior root at which this conditional polynomial equals the preceding mean, or use the midpoint if constant. Such a root exists by continuity and strictly positive density in the interior. Thus the completed pair has $P_{jN}^q={\cal L}P_{jN}^q$, and
$$
 t-j f(X)\ge v_{jN}\ge r_{jN}.
$$

Use the median partition of Section 4 for these fields. It has hard fraction exactly $1/2$ and its actual effective tensor $A_j$ satisfies $D(A_j,t)\le f(X)$. If a finite pixel realization is preferred, partition into equal cubes on an even grid. Assign exactly half by sorting the center differences with lexicographic tie breaking. Take the grid fine enough that each $w_r$ varies by at most $1/(2j^2)$ in a cube. Such a mesh follows by summing the absolute Fourier amplitudes times $2\pi$ times the frequency norms for a gradient bound. The two half-volume minima, for actual and center-sampled costs, differ by at most $1/(2j^2)$ and the same bound applies on the chosen partition. Its cost is at most $f(X)+1/j^2$.

In particular at the chosen indices, for the pixel version,
$$
 t\ge M-1/j,\qquad
 \|A_j-T(t)\|_{\rm HS}^2\le 6\left((2-M+1/j)/j+1/j^2\right).
$$
Every cluster point of $t$ is therefore feasible and at least $M$, hence is $M$. This proves $A_j\to T(M)$ and matches the bound with exact fractions, allowing anisotropy at every finite stage. Equivalently the full finite construction has $\lim_{j\to\infty}\limsup_{N\to\infty}\|A_{jN}-T(M)\|_{\rm HS}=0$ by the same compactness argument.

The gap between the simple numbers in (2) is not a truncation error estimate for (1). The remaining numerical issue is effective control on the number of modes required to approach the continuum optimum. Equations (6)–(9) bound the other errors only. The order of limits has not been exchanged.

## References and relation to prior work

* [Zhang and Cui, proposal #9414](https://github.com/OpenRSI-Foundation/physics-commons/issues/9414), [fixed proof](https://github.com/DelicateNorman/elastic-corner/blob/12de8caf7360aa2420027d231cb4bee00e56cc3a/proof.md). The cubic seed, mixed identities and shear trials are taken from there. The small-step iteration, sixth-moment refinement and section evaluation are the additional arguments here.
* [Ma, #12553](https://github.com/OpenRSI-Foundation/physics-commons/issues/12553), [orthogonal-axis proof](https://github.com/yuema137/physics-commons-tasks/blob/fca62fd9ed2668cf533d9a4c3679d7a825b2d80f/results/pc-091062-elastic-axes/elastic-orthogonal.md). Its upper numerical endpoint bounds the constructed scheme only.
* G. W. Milton, [Some open problems in the theory of composites](https://arxiv.org/abs/2008.03394v1), Problem 14. P. Bogdan, [On fourteen problems in the theory of composites](https://arxiv.org/abs/2611.29402v3), Problem 14. C. Kern, [Limits to the Elastic Moduli of Three-Dimensional Composites](https://arxiv.org/abs/2612.35862v1). This calculation addresses the specified finite pair and fixed corner, not all of Problem 14.

# Sharp onset of perfect false matches in the unmodified two-basis test

Denis Titov · Independent researcher · PC-5644

## 1. Statement

Use the ordinary two-setting sum of matched probabilities in the computational basis and a second mutually unbiased basis, with the complex conjugate targets at Bob. Each of the four local POVMs has $d$ labelled outcomes and its own bound
$$
 \ell(E)=d-\sum_{j=0}^{d-1}\langle e_j,E_j e_j\rangle\ \le B=d\varepsilon ,
$$
written in its target coordinates. Allow arbitrary positive effects summing to identity. Set $N=d-1$, $c=1/\sqrt d$, $a_*=\sqrt{(1+c)/2}$, $\theta_*=\arccos a_*$ and
$$
 g(t)=2t+(1-1/N)(1-\sqrt{1-t})^2,\qquad
 B_*=g((1-c)/2),\qquad \varepsilon_*=B_*/d.
$$
Write $W_d(B)$ for the maximum over separable states and these POVMs for the specified bases. All maxima exist by finite dimensional compactness.

**Theorem.** For every $d\ge3$ and every such pair of bases,
$$
 W_d(B)=2\quad\Longleftrightarrow\quad B\ge B_* .
$$
At threshold every maximizing product strategy has, on each arm, a state bisecting one labelled ray from each basis. The labels match between arms. The detectors at threshold are the projective rotations described below. Moreover, for each fixed dimension there exists $\delta_d>0$ such that for $B_*-\delta_d<B<B_*$,
$$
 \boxed{W_d(B)=2\left(\cos^4(\theta_*-\theta)+
                \frac{\sin^4(\theta_*-\theta)}{N}\right)},\qquad
 g(\sin^2\theta)=B,\quad 0<\theta<\theta_* . \tag{1}
$$
In particular the onset has the sharp asymptotic
$$
 2-W_d(B)\sim
 \frac{4(B_*-B)^2}{[g'(\sin^2\theta_*)\sin(2\theta_*)]^2}.
$$
The interval assertion is local in the error, with no explicit numerical width asserted. For the Fourier case this proves optimality of the bisector branch of [Moreno et al., Supplement II–III](https://arxiv.org/abs/2606.20396v2) on an interval below saturation and throughout saturation. The attainable family and numerical evidence are theirs. Our claim concerns the converse for all POVMs. We do not settle the entire intermediate curve or report laboratory measurements.

**Reduction.** On a product state write the per-setting probability vectors as $p_s,q_s$. The score is at most the average of the two arms' scores $\sum_s\|p_s\|^2$ and $\sum_s\|q_s\|^2$. The one-arm maxima agree by conjugation, and conjugating an optimum attains equality. Convexity in the separable preparation at fixed devices therefore reduces the problem to maximizing the sum of collision probabilities on one pure input. Changes of target phases and permutations are harmless. For any chosen peaks write their target vectors as $e,f$ with $\langle e,f\rangle=c$. Both have index zero in their respective coordinates. Their normalized bisector is $u_*=(e+f)/\sqrt{2+2c}$. Its coordinates in each basis can be phased as $a_* e_0+\sqrt{1-a_*^2}\,v_*$ where $v_*=(1,\ldots,1)/\sqrt N$ on the remaining coordinates.

## 2. A sharp constraint for one deterministic output

Let $u=a e_0+\sqrt{t}\,v$ with $a=\sqrt{1-t}\ge0$ and $v$ unit in the remaining coordinates. Suppose output zero has probability one. Then $E_0=|u\rangle\langle u|+H$, with $0\le H\le I_{u^\perp}$ and all other effects supported on $u^\perp$. Put $x=\langle e_0,H e_0\rangle$. The loss on label zero is $t-x$, and the loss on the remaining labels is at least the trace of $E_0$ on those coordinates, $t+\mathrm{tr}H-x$. Thus
$$
 \ell(E)\ge 2t+\mathrm{tr}H-2x\ge\min(2t,1)
$$
using $x\le t$ and $x\le t\,\mathrm{tr}H$. In particular a loss below 1 implies $a>1/\sqrt2$.

Assume this last amplitude bound and put $q=1-a$, $\gamma=1-q/N$, $D=I-qvv^*$. Identify $u^\perp$ with the other $N$ coordinates by the rotation carrying $e_0$ to $u$ in the plane of $e_0,v$. The remaining target vectors projected onto this complement become $D e_j$, and $e_0$ projects to $-\sqrt t\,v$. The maximum calibration sum on the complement is bounded above by $\mathrm{tr}Y$ whenever
$$
 Y\succeq D e_j e_j^*D\quad(j>0),\qquad Y\succeq t vv^*.
$$
Indeed pair each inequality with the corresponding effect and sum.

Put $p_j=|v_j|^2$, $R=\mathrm{diag}(p_j-1/N)$, $M=(D+qR)/\gamma$ and $Y=DM^{-1}D$. Here $D+qR\succeq (a-q/N)I>0$. The diagonal entries of $M$ equal one, and $v^* M v\le1$ by $\sum p_j^2\le1$. The first dual inequalities follow by the rank-one test $e_j^*DY^{-1}D e_j=1$. The last is strict because $t\,v^*Y^{-1}v\le t/a^2<1$. Expanding $D=(D+qR)-qR$ gives
$$
 \mathrm{tr} Y=\gamma\left(N-q+q^2\mathrm{tr}[R(D+qR)^{-1}R]\right).
$$
Since $d-a^2-\gamma(N-q)=g(t)$, this yields
$$
 \ell(E)\ge g(t)-\frac{\gamma q^2}{a-q/N}\sum_{j>0}(p_j-1/N)^2. \tag{2}
$$

Let $v_0$ be any flat unit vector on the remaining coordinates. The squared deviations from the mean of the $p_j$ do not exceed their squared deviations from the common value $|\langle v_0,v\rangle|^2/N$. Factoring the differences of squared moduli gives the bound
$(1+1/\sqrt N)^2\|(I-v_0v_0^*)v\|^2$.
Moreover
$$
 \frac{\gamma q^2(1+1/\sqrt N)^2}{t(a-q/N)}
 \le\frac{(1-1/\sqrt2)(1+1/\sqrt2)^2}
 {(1+1/\sqrt2)(1/\sqrt2-(1-1/\sqrt2)/2)}<9/10 .
$$
At $t=0$ use the trivial bound. Consequently
$$
 \ell(E)\ge g(t)-\tfrac9{10}\operatorname{dist}(u,\mathrm{span}\{e_0,v_0\})^2. \tag{3}
$$

For flat $v$ the bound (2) is attained by measuring in the rotated basis. The diagonal amplitudes are $a,\gamma,\ldots,\gamma$. The dual is $Y=\gamma D$, and $Y-De_j e_j^*D$ has kernel exactly $\mathbb C e_j$ by direct multiplication and the rank-one test. The slack for output zero is positive definite. Equality forces $H=0$ and the remaining effects on the complement to be precisely the coordinate projections there. Thus this optimal deterministic detector is unique as a labelled POVM.

## 3. Combining the settings

Let $t_0,t_1$ be one minus the squared overlaps with $e,f$, and $r$ the norm of the component of $u$ perpendicular to their plane. In this plane use the normalized sum $u_*$ and normalized difference $u_-$. The spectrum of $ee^*+ff^*$ gives
$$
 t_0+t_1=1-c+2c|\langle u_-,u\rangle|^2+(1+c)r^2.
$$
For the flat vector in (3) use the normalized transverse projection of the other target. Both distances in that equation are now $r$. By convexity and $g'\ge2$, two deterministic detectors each with loss below 1 obey
$$
 \frac{\ell_0+\ell_1}{2}\ge B_*+2c|\langle u_-,u\rangle|^2+(1+c-9/10)r^2. \tag{4}
$$
For dimensions where $B_*\ge1$ a supplementary argument is needed because the first reduction in §2 only applies below 1. We give that extension next.
### The high-dimensional exception to the first reduction

If $B_*\ge1$, then $B_*<1.086-c$ gives $c<0.086$, $N\ge135$. We prove that the two deterministic detectors with $\ell_s\le B_*$ necessarily have $a_s>2/3$, and that (3) holds there with $0.93$ in place of $0.9$. This also handles the endpoint $B_*=1$.

For $2/3\le a\le1/\sqrt2$, set $V=\sum(p_j-1/N)^2$. Add $\lambda vv^*$ to the dual $Y$ of §2 with
$$
 \lambda=\left(t-\frac{a^2\gamma}{a+q V}\right)_+ .
$$
Indeed $v^*Y^{-1}v=(a+qV)/(a^2\gamma)$, so this restores the last inequality and costs $\lambda$. Since $t-a\gamma<0$ and $V\le1$,
$$
 \lambda\le(t-a\gamma+qV)_+\le (t-a\gamma+q)_+ V .
$$
The coefficient of the squared distance in (3) is thus at most
$$
 2(1+1/\sqrt{135})^2
 \left(\frac{1/9}{2/3-1/405}+
 \frac59-\frac23(1-1/405)+\frac13\right)<0.93 .
$$

To exclude $a\le2/3$, fix $v$ and use the complement description in §2. The minimum deterministic loss as a function of $q=1-a$ is concave. For each fixed complement POVM the calibration sum is
$$
 (1-q)^2+(2q-q^2)\langle v,Hv\rangle+
 \sum_{j>0}\langle (I-qvv^*)e_j,E_j'(I-qvv^*)e_j\rangle,
$$
where $H,E'_j$ are in complement coordinates. Its quadratic coefficient is nonnegative, and an infimum of concave losses is concave. Hence for $q\in[1/3,1]$ at least one endpoint has minimum loss at most $B_*$.

At $q=1$ the target vector labelled zero contributes at most one to the calibration sum. The other targets project onto $v^\perp$ in the tail space with squared lengths $1-p_j$. The success weights on the normalized projected vectors are between zero and one with sum at most $N-1$, by the trace bound on that space. Assign zero to a vanished projection. Thus their weighted sum is at most $N-2+p_{\max}$, so the loss is at least $2-p_{\max}$.

At $q=1/3$ the sharpened dual above gives loss at least
$$
 \frac{10}9+\frac{1-1/135}9-\frac{V/9}{2/3-1/405}
 -\left(\frac59-\frac{(4/9)(1-1/405)}{2/3+V/3}\right)_+ .
$$
This decreasing expression exceeds $1.099$ at $V=0.54$ and $1.059$ at $V=0.65$. Since $\sum p_j^2\le p_{\max}$ and also $\sum p_j^2\le p_{\max}^2+(1-p_{\max})^2$, either endpoint implies $p_{\max}>0.64$ for $\ell\le B_*$. If $c>0.045$ then $B_*<1.041$ and the stronger conclusion is $p_{\max}>0.77$.

Consequently a state with $a\le2/3$ has squared projection greater than $0.64$ onto the span of two labels in this basis, and greater than $0.77$ when $c>0.045$. Its amplitude in any ray of the other basis is at most $\sqrt{0.36}+\sqrt2\,0.045<2/3$ in the first regime $c\le0.045$ and $\sqrt{0.23}+\sqrt2\,0.086<2/3$ in the second. Thus both bases would have two-label subspaces carrying more than $0.64$ each. This contradicts the bound $1+2c<1.28$ for the sum of squared projections. Indeed the cross Gram matrix of the two orthonormal pairs has norm at most $2c$ by its Frobenius norm, and the concatenated Gram matrix has norm at most $1+2c$.

This completes the reduction. Equation (4) with $0.93$ replacing $9/10$ holds for all candidates at or below threshold. It forces the bisector and equality for both devices. Conversely rotate $e_0$ towards $v_*$ by $\theta_*$ in each basis, acting identically on the orthogonal complement of that real plane. Each measurement has loss $B_*$ and deterministic output. This proves the threshold and equality statement.

## 4. Why the same family stays optimal just below the threshold

All smooth coordinates here are real, including real and imaginary components of complex amplitudes. Fix one of the two settings, a peak label and the bisector. Work near this point in projective space using the representative whose peak amplitude is positive. Write $\theta_j$ for the unique optimum measurement basis at the threshold, phased so $\theta_0=u_*$.

**Local calibration as a function of leakage.** Dilate a POVM to an isometry $V:\mathbb C^d\to\bigoplus_{j=0}^{d-1}\mathbb C^d$ with coordinate blocks $V_j$ and effects $V_j^*V_j$. Near the optimum use block unitaries so $V_j\theta_j$ lies along the first coordinate of block $j$ with positive real amplitude. This local slice is smooth because rotations and phase in that block can move the normalized image arbitrarily on its unit sphere. Every realization with effects approaching the optimum has representatives approaching the distinguished isometry $V_*$ sending $\theta_j$ to the first coordinate of block $j$. Indeed the other block norms of each column tend to zero.

Let $b=(V_j u)_{j>0}$ be the unwanted amplitudes, retaining **all** block coordinates. This map on the slice at $V_*,u_*$ is a submersion in $V$. For any variation of the image of $\theta_0$ into the other blocks, take the skew-adjoint infinitesimal rotation between its original image and the prescribed variation. The images of the other $\theta_j$ change only in block zero to first order, respecting the slice. Thus one can use $u,b$ and further fibre coordinates as smooth local coordinates by the implicit function theorem.

At fixed $u=u_*,b=0$ the calibration loss has positive definite Hessian in the fibre coordinates. To see this, put $W_j=V_j|_{u_*^\perp}$. The excess above $B_*$ is exactly
$$
 \mathrm{tr}(S_0 W_0^*W_0)+\sum_{j>0}\mathrm{tr}(S_j W_j^* W_j),
$$
where $S_0=Y-t vv^*$ is positive definite and $S_j=Y-D e_j e_j^*D$ has kernel $\mathbb C\theta_j$ in the complement identification of §2. This identity follows by summing the dual gaps, since $V_0u_*$ is a unit vector perpendicular to $W_0$ and $V_j u_*=0$ for $j>0$. Each term is a squared linear norm vanishing at $V_*$. A zero second variation would require $\dot W_0=0$ and $\dot W_j$ supported on input $\theta_j$ alone for $j>0$. The gauge condition and the unit length of each column force those remaining derivatives to be zero, including the image of $\theta_0$. This proves definiteness.

Minimizing over these further coordinates therefore gives a smooth local cost $C(u,b)$, with a unique minimizing isometry in the slice at each fixed $u,b$. This follows by solving the fibre gradient equation and shrinking the neighbourhood to keep positive fibre Hessian. Write $G(u)=C(u,0)$. The derivative $C_b(u_*,0)$ is nonzero. With $u$ fixed at the bisector, varying the angle $\theta$ of the rotated detector changes its calibration loss $g(\sin^2\theta)$ with nonzero derivative at $\theta_*$. The fibre derivative is zero, so this change must enter through $b$.

**One-sided optimum.** For fixed $u$ and cap $B$, the collision loss is
$$
 h(b)=1-\sum_j p_j^2=2\|b\|^2-\|b\|^4-\sum_{j>0}\|b_j\|^4 .
$$
When $G(u)\le B$ the minimum is zero. Otherwise put $t'=G(u)-B>0$ and solve
$$
 h_b(b)+\lambda C_b(u,b)=0,\qquad C(u,b)-G(u)+t'=0 .
$$
At $t'=0$ the solution is $b=0,\lambda=0$. The derivative in $b,\lambda$ is the bordered matrix with leading block $4I$, border $C_b\ne0$ and bottom entry zero. Hence the branch is smooth for signed $t'$ near zero, with $b'=-C_b/\|C_b\|^2$ and $\lambda'=4/\|C_b\|^2$ at zero. For $t'>0$ small it gives the unique local minimum in a fixed small ball since $\lambda>0$ and $h+\lambda C$ there has positive definite Hessian. Thus the optimal loss near this detector equals
$$
 a(u,B)(G(u)-B)_+^2,\qquad a(u_*,B_*)>0, \tag{5}
$$
with smooth $a$ by factoring the double zero on the signed branch. For actual strategies outside this neighbourhood, compactness will be used below.

**The two settings.** Denote the two functions by $G_s,a_s$, $s=0,1$. At $u_*$ they agree between settings by their identical local coordinates. In projective coordinates $z$ centered at $u_*$ put
$$
 y=(G_0+G_1)/2-B_*,\qquad x=(G_0-G_1)/2,\qquad s=B_*-B+y .
$$
The bounds in §§2–3 hold locally for both $G_s$ by continuity of the overlaps, so $y\ge c_1\|z\|^2$ with $c_1>0$. Both $G_s$ are smooth, and $x=O(\|z\|)$. Also
$$
 a_0+a_1=2\kappa(B)+O(\|z\|^2),\quad
 a_0-a_1=O(\|z\|),\qquad \kappa(B):=a_0(u_*,B)=a_1(u_*,B)>0 .
$$
To verify the absence of a first-order term, the one-setting problem at the phased bisector is invariant under permutations of the tail coordinates and complex conjugation. These symmetries preserve the slice up to output block unitaries and preserve $h$. Its invariant real tangent directions are along the real two-ray plane, after fixing phase. Thus each gradient is a multiple of the tangent to changing the angle in that plane, with the same coefficient in the two local systems. Their angle directions at the bisector are opposite. This reasoning applies to the smooth continuation in (5) as well, by uniqueness of the signed branch.

For $s\ge0$ one has
$(s+x)_+^2+(s-x)_+^2\ge2s^2+x^2$
and the absolute difference is at most $4s|x|+2x^2$. In the sum of (5) the error from the odd coefficient is therefore bounded by a constant times $\|z\|(s|x|+x^2)$. Absorb the mixed term by a fraction of the positive $x^2$ term and a constant times $\|z\|^2s^2$. After shrinking the neighbourhood the total loss is at least
$$
 2\kappa(B)s^2+c_2 x^2-C_2\|z\|^2s^2 .
$$
Since $s^2-(B_*-B)^2\ge s y\ge c_1 s\|z\|^2$, this exceeds the loss at $z=0$ whenever $z\ne0$ and $B\le B_*$ sufficiently close. Thus the bisector is optimal locally.

At the bisector the optimal detector for $B<B_*$ is projective. Unitaries rotating the unused extra coordinates in each output block preserve the gauge, cost, constraint and objective. Uniqueness of the minimizing branch forces all such extra rows to vanish. Permutation and conjugation symmetry force the remaining unitary to be real and commute with tail permutations. Hence it acts by a rotation on the two-dimensional constant-tail plane and by a scalar sign on its orthogonal complement. Continuity at the threshold fixes the sign and the orientation. Active calibration gives exactly the angle in (1). Its nonpeak probabilities are all $\sin^2(\theta_*-\theta)/N$. Equivalently set $\delta=(1-\cos\theta)/N$ in the vectors of Moreno et al. and change signs on the nonpeak vectors.

Finally the bisector construction approaches 2 as $B\uparrow B_*$. Along any sequence of global optimizers in that limit, a convergent subsequence of states and effects must achieve 2 at the threshold. By §3 there are only the finitely many peak choices and their unique optimal effects, so the local argument covers all sufficiently close budgets. Uniformity over mutual unbiased pairs in fixed dimension follows from compactness of the pairs and the identical local cost in target coordinates. More explicitly the two settings' charts and the phasings can be chosen smoothly near each pair since all overlaps have fixed nonzero modulus. The positive constant in (4) is independent of the pair. A finite cover then suffices. This proves (1).
## 5. An explicit bound everywhere below threshold

The unknown width in (1) need not be estimated to use the following conservative ordinary-score test. For $0\le B<B_*$ put
$$
 r=\left(1-\frac{(\sqrt{B_*}-\sqrt B)^2}{4}\right)^2 .
 \qquad W_d(B)\le 1+r^2+(1-r)^2<2 . \tag{6}
$$
In a single setting write $p$ for the peak probability. Rotate the unit image $Vu$ of the input in the dilation into its normalized projection on the peak block. This is a plane rotation with cosine $\sqrt p$ (identity if $p=1$). The Frobenius norm of the change of the isometry is at most the Frobenius norm of the rotation minus identity, $2\sqrt{1-\sqrt p}$. In target input coordinates $\sqrt{\ell}$ is the Frobenius norm of the part of the isometry outside the matching output blocks. Its increase is thus at most the same number. If both peaks exceeded $r$, both rotated devices would be deterministic with calibration loss strictly below $B_*$, contradicting §3. Since $B_*<1.086$, we have $r>1/2$. A probability vector capped by $r$ has collision probability at most $r^2+(1-r)^2$ by filling the largest coordinates first. The one-arm reduction gives (6).

For example at $d=61$ the previous necessary cap from [#612, §4](https://github.com/OpenRSI-Foundation/physics-commons/issues/612) was about $0.714724\%$. The exact cap for a perfect separable match is about $1.529385\%$. At $\varepsilon=0.007$, (6) gives $W_{61}<1.90823$. A maximally entangled input in the target convention always scores at least $2(1-2\varepsilon)^2=1.944392$ at that cap. To recall the argument from [#413](https://github.com/OpenRSI-Foundation/physics-commons/issues/413), for one matched pair let $A$ be Alice's transposed effect, $F$ Bob's effect and $q$ their common target vector. Put $x=q^*Aq,\ y=q^*Fq$. Then
$$
 \sqrt{\mathrm{tr}(AF)}\ge
 [\sqrt{xy}-\sqrt{(1-x)(1-y)}]_+\ge [x+y-1]_+ .
$$
For the first inequality test $\sqrt A\sqrt F$ between the normalized images $\sqrt A q,\sqrt F q$ and use $\|Aq-xq\|^2\le x(1-x)$ and the corresponding estimate for $F$. Zero images are immediate. For the second use $\sqrt{xy}+\sqrt{(1-x)(1-y)}\le1$ and factor $xy-(1-x)(1-y)$. Average the squares over labels and use convexity, since each matched probability is $\mathrm{tr}(AF)/d$. This is a guarantee for exact probabilities at the stated calibration, not a claim about statistical estimation or experimental realization.

The additional trusted randomization of #612 and the nonlinear test of #413 address different scores or protocols. Here the ordinary linear test excludes separability above the bound. Results for higher Schmidt numbers, the global optimality of the proposed attack throughout the intermediate region and an experimental demonstration remain outside this proof.

# Sharp gradient threshold for normal observers on a fixed surface

Partial result for [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976). Symbols and the two measurements are specified below. [Concentration](concentration.md) proves sharpness. [Geometry](geometry.md) connects the constraint to the surface and considers its limitations. All scalar minima below are taken separately.

## 1. Data and assertion

Let $S$ be a smooth connected closed oriented spacelike surface of area $4\pi R^2$ with a smooth oriented and time-oriented normal frame. Fix its smooth data. Use the surface metric $g$ for spin operators and $\gamma=g/R^2$ for the dimensionless budget. Write $\Gamma$ for chirality. In Pauli notation $c_a=-\Gamma\sigma_a$ and $D=c_a\nabla^S_a$. For each of a fixed finite collection of spin lifts take
$$
 \mathcal A_a=\nabla^S_a+(h_{ab}c_b+K_{ab}\sigma_b+Z_a\Gamma)/2,\qquad
 F=c_a\mathcal A_a=D-\tfrac12\operatorname{tr}h
  -\tfrac12\operatorname{tr}K_T\,\Gamma+\tfrac12\sigma(Z).
$$
Here $h,K_T$ are the tangential second forms of the outward and future normals and $Z$ the normal connection form as in [the calibration conventions](spherical-geometry.md). $F$ is self-adjoint elliptic, with compact resolvent and both spectral tails infinite. Real smooth rapidity $f$ acts by
$$
 G=G_f=e^{-f\Gamma/2},\qquad
 \mathcal A_f G=G\mathcal A,\qquad F_f=G^{-1}F G^{-1}.
 \tag{1}
$$
The derivative identity is the change of spin frame, with $Z\mapsto Z+df$ and $h\pm K_T\mapsto e^{\pm f}(h\pm K_T)$. The second uses $c_a G=G^{-1}c_a$.

Use the index labels of [#13531, §§2–3](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). For $P_*=1_{(-\infty,0)}(D+\Gamma/R)$, $P_t=1_{(-\infty,t)}(F_f)$ let $i(t)$ be the index of $P_*:\operatorname{ran}P_t\to\operatorname{ran}P_*$. Set $\alpha_j=\inf\{t:i(t)\ge j\}$, $j=-1,0,1,2$. Use $d_1,d_2$ for the two smallest singular values of $\mathcal A_f$, with multiplicities. Across $N$ lifts define
$$
 u_j=R\max_\sigma\alpha_j^\sigma,\quad
 v_j=\sqrt{2}R\min_\sigma d_j^\sigma,\quad
 s=\frac{R}{4N}\sum_\sigma(\alpha_1^\sigma+\alpha_2^\sigma-\alpha_0^\sigma-\alpha_{-1}^\sigma).
$$
Assume $u_1(0)\ge0$. One sufficient input is a compatible spin filling obeying the dominant energy condition by the cited sign theorem. We use this implication as an input. The finite-lift convention is from [#14187, §3](https://github.com/DTitovAI/physics-commons-research/blob/820184cf4a9d2357197334e9f2cb06bc41eee2e4/pc-976-fill/proof.md).

For $j=1,2$ use either the earlier reading $t=\min(u,v)$ or the [spherical calibration](round.md)
$$
 x=\begin{cases}u&u\le v,\\ v+dw/(d+w)&u>v,\end{cases}
 \quad d=u-v,\quad w=v\left(\frac{u+v-2s}{u+v+2s}\right)^2\quad (u>v),
 \qquad q=H_s(x)=\frac{s^2+(x-s)|x-s|}{2}.
 \tag{2}
$$
For either pair of readings $z$ the energy and mass are $E=R(z_1+z_2)/2$, $m=R\sqrt{z_1z_2}$. For $u,v,s\ge0$ we have $t\le x\le u$, $q=0$ iff $t=0$, and
$$
 q\ge x^2/4,\qquad q\le (s+u)^2.
 \tag{3}
$$
Indeed for $x\le s$ the lower bound improves to $x^2/2$ and for $x\ge s$ the excess over $x^2/4$ is $(s-x/2)^2$. Both branches in (2) extend continuously at their common edge since $0\le x-v\le d$ on the active side.

Fix $1\le p<\infty$, and use unnormalized area in the gradient integral. For any of these four observables $X$ let
$$
 I_p(B)=\inf\{X(f): f\in C^\infty(S,\mathbb R),\
 \int_S f\,dA_\gamma=0,\ \|df\|_{L^p(\gamma)}\le B\}.
$$

**Theorem.** Assume $X(0)>0$. Constants below are positive and may depend on the fixed data, $X$ and $p$.
* At $p=2$, every finite $B$ gives a strictly positive minimum in the $H^1$ class with the same constraints and the same value as the smooth infimum. For $B\ge1$,
$$
 c_1 e^{-C_1B^2}\le I_2(B)\le C_2 e^{-c_2B^2}.
 \tag{4}
$$
* For $2<p<\infty$ there is a strictly positive minimum in the corresponding $W^{1,p}$ class, consisting of continuous representatives. The bounds in (4) hold with $B$ replacing $B^2$ and possibly different constants.
* For $1\le p<2$ and any $B>0$, $I_p(B)=0$. It is not attained by a smooth observer. A single sequence of mean-zero smooth rapidities tends to zero in every such $W^{1,p}$ and sends all four observables to zero.

The exponent in the budget is determined here up to constants in the logarithm. There is no assertion of a best coefficient. If $X(0)=0$ the value stays zero throughout the smooth orbit and its indicated weak extensions. The class is relative to a fixed reference and excludes free constant boosts. No smooth attainment, uniqueness or common optimizing observer for different quantities is assumed. At $p=2$ a representative is in general only defined almost everywhere. The extension is intrinsic to these readings by approximation. It requires no definition of the differentiated boosted operator on all of $H^1$.

## 2. Exponential estimates on a surface

Use $\operatorname{Avg}_U$ for integration divided by the area of $U$. On a coordinate disk $D_0$ use Euclidean averages. For $q\ge2$,
$$
 \big(\operatorname{Avg}_{D_0}|f-f_{D_0}|^q\big)^{1/q}
 \le C\sqrt q\,\|\partial f\|_{L^2(D_0)}.
$$
Rescale to the unit disk. Average the fundamental theorem along line segments from a point $x$ to the rest of the disk. Polar integration first in the endpoint radius gives a bound by $C\int_{D_0}|\partial f(y)|/|x-y|\,dy$. Use Young's inequality with the kernel truncated at radius two and exponent $2q/(q+2)$, whose norm is at most $C\sqrt q$. Approximation gives the inequality in $H^1$. With a fixed finite atlas and global Poincaré, the same estimate holds globally for mean-zero $f$. Summing the even powers with a sufficiently small coefficient gives a uniform average bound on $\exp(c |f-f_{D_0}|^2/B^2)$, using $k!\ge(k/e)^k$. Thus for all $a\ge0$
$$
 \operatorname{Avg}_{D_0} e^{a|f-f_{D_0}|}\le C e^{C a^2 B^2},\qquad
 \operatorname{Avg}_S e^{a|f|}\le C e^{C a^2 B^2},
 \tag{5}
$$
where $B$ bounds $\|df\|_2$. The zero-budget case is immediate. Constants are uniform down to arbitrarily small disks inside the charts.

On weakly convergent bounded mean-zero $H^1$ sequences $f_n\rightharpoonup f$, the weights $G_n^{\pm1}$ and $e^{\pm f_n}$ converge strongly in every finite $L^q$, by Rellich and (5) at a larger exponent. Also $\|G^{\pm1}-I\|_q+\|G^2-I\|_q=O_q(B)$ for $B\le1$, by Hölder and $|e^t-1|\le |t|e^{|t|}$. The local version gives the uniform product bound
$$
 (\operatorname{Avg}_{D_0}w)(\operatorname{Avg}_{D_0}w^{-1})\le C(B),\qquad w=e^{\pm f}.
 \tag{6}
$$
These nonsharp estimates suffice. For background on related mean-zero exponential inequalities see [Zhang](https://arxiv.org/abs/2012.00973).

## 3. Signed levels including a kernel

Let $K=\ker F$, $A=F^\#$ the inverse extended by zero on $K$, and $\Pi_f$ the $L^2$ projection onto $(G K)^\perp$. By elliptic estimates $A:L^{3/2}\to W^{1,3/2}$ is bounded, with compact inclusion into $L^3$. For example the estimate follows from the first-order elliptic estimate and exclusion of the kernel by compactness, then extension on smooth inputs. Define
$$
 J_f=\Pi_f G A G\Pi_f .
 \tag{7}
$$
This is compact and self-adjoint on $L^2$. The multiplications pass from $L^2$ to $L^{3/2}$ and from $L^3$ to $L^2$ by the $L^6$ norm of $G$. The finite Gram matrix of $G K$ stays invertible at each finite $H^1$ limit. Thus (7) converges in operator norm under bounded weak $H^1$ convergence. For smooth $f$, solving (1) on the kernel complement gives precisely $J_f=F_f^\#$.

For general $H^1$ rapidity the kernel in (7) is exactly $G K$. Indeed if $y\perp G K$ and $J_f y=0$ then $A G y\in K$ and also $A G y\perp K$, hence $G y\in K$. Since $G y$ annihilates $K$ this gives $y=0$. Pairings with the smooth kernel are valid on $L^{3/2}$. Both signs have infinitely many levels by testing on $G^{-1}$ times arbitrary finite spans of smooth eigenvectors of $F$ of the relevant sign. These trials are orthogonal to $G K$.

For smooth boosts the two counts $i(0)$ and $i(0+)$ are fixed along the path $tf$ by constant nullity and a local cut separated from zero. Therefore a label $j$ with $i(0)<j\le i(0+)$ stays zero. Above it use the reciprocal of the $(j-i(0+))$-th largest positive eigenvalue of $J_f$, below it the reciprocal of its $(i(0)-j+1)$-th most negative eigenvalue. This gives the required continuous extension including ties. All nonzero slots have modulus at least
$$
 \|J_f\|^{-1}\ge c\|G\|_6^{-2}\ge c' e^{-C B^2}.
 \tag{8}
$$
In particular the signs and zeros of the maxima used in §1 persist.

## 4. Residual singular values

On unboosted spinors use the quotient $\|G\mathcal A\psi\|_2/\|G\psi\|_2$. Take the maximal graph space with $\psi,\mathcal A\psi$ locally integrable in the distributional sense and both weighted norms finite. For smooth $f$ this gives the original min-max by (1). In general it is a Hilbert graph space since multiplying the weighted variables by $G^{-1}\in L^6$ identifies any graph limit distributionally. Bounded graph norm gives a bound in $W^{1,3/2}$, hence in $L^6$, by the same multiplication and the smooth connection formula.

**Density.** In frames diagonalizing $\Gamma$, $G\partial\psi$ is square integrable because the smooth lower-order terms multiplied by $G$ are in $L^2$ by $G\in L^3$, $\psi\in L^6$. Cut off inside a chart. Ordinary mollification approximates each component and its derivatives in $L^2(w)$ for the corresponding weight (6). In detail, for a bounded rescaled positive mollifier supported on $D_\epsilon(x)$,
$$
 |\rho_\epsilon*t(x)|^2\le C\big(\operatorname{Avg}_{D_\epsilon(x)} |t|^2w\big)
 \big(\operatorname{Avg}_{D_\epsilon(x)} w^{-1}\big).
$$
Multiply by $w(x)$ and integrate. Interchange the first average with integration and enlarge both weight integrals to the disk of radius $2\epsilon$ around the source point. The resulting bound is $C(B)\int |t|^2w$ by (6). Continuous compactly supported functions are dense for the locally finite weighted measure, so this uniform bound gives convergence. The same mollifications also converge in ordinary $W^{1,3/2}$, hence $L^6$, controlling the nondiagonal lower terms. A partition of unity proves smooth density in the graph norm.

**Compactness and passage to the limit.** For bounded weak $H^1$ convergence $f_n\rightharpoonup f$ and uniformly bounded graph norms, extract $\psi_n\to\psi$ strongly in $L^3$ by the $W^{1,3/2}$ bound. Then $G_n\psi_n\to G\psi$ strongly in $L^2$. A weak $L^2$ limit of $G_n\mathcal A\psi_n$ equals $G\mathcal A\psi$, since multiplication by $G_n^{-1}$ passes to the limit against smooth tests. This argument includes the constant sequence $f_n=f$, giving compact inclusion for the fixed graph problem. Its dense domain after multiplication by $G$ follows also by orthogonality to $G$ times smooth tests.

Apply this extraction to a weighted orthonormal system of the first $j$ minimizing modes along a subsequence realizing the lower limit. The values are uniformly bounded by fixed smooth trials. The limit preserves the Gram matrix and weak lower semicontinuity applies to each linear combination, proving $\liminf d_j(f_n)\ge d_j(f)$. Smooth trial spaces by density give the opposite upper limit. The kernel dimension is exactly $\dim\ker\mathcal A$, since vanishing is the unboosted parallel equation, whose weak solutions are smooth.

For the first nonzero singular value let $G\psi\perp G\ker\mathcal A$ and let $P$ be unweighted kernel projection. By elliptic Poincaré and Sobolev,
$$
 \|G\psi\|_2\le\|G(\psi-P\psi)\|_2
 \le C\|G\|_6\|\mathcal A\psi\|_{3/2}
 \le C\|G\|_6\|G^{-1}\|_6\|G\mathcal A\psi\|_2 .
$$
The middle estimate follows by contradiction using compactness on the kernel complement and the first-order estimate for the connection. This proves the analogue of (8).

## 5. Attainment

For $p\ge2$ finite, mean zero and the bound give weak sequential compactness in $W^{1,p}$ and boundedness in $H^1$. Sections 3–4 and (2) imply sequential continuity of the observables there. The direct minimum equals the smooth infimum by smooth strong approximation, subtracting the mean and scaling by $\min(1,B/\|df_n\|_p)$ when the latter norm is nonzero. For $B=0$ use $f=0$. Equations (3) and (8) give the positive lower bounds at $p=2$ including the case where only one slot contributes to the energy. For $p>2$ use $\|f\|_\infty\le C_p B$ by the mean condition and Sobolev embedding in (8) and §4. The [concentration construction](concentration.md) completes the proof.

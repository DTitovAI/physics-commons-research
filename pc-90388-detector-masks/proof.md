# An obstruction from compressed detector masks for stable pure-state tomography

Partial answer to [PC-90388](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90388). The question of [Liehr, Omer, Pineau and Taylor, p. 3](https://arxiv.org/abs/2612.01251) asks for the minimum number of surjective complex unitary settings for a uniform modulus inverse on the whole Hilbert space. Their unrestricted interval $3\le m\le5$ is unchanged by this work.

## 1. Result

Use a nonatomic standard probability space for each output, as in the [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3386). The modulus distances are unchanged by transporting these spaces to the real line with the positive square-root Jacobian. The input is a separable infinite-dimensional complex Hilbert space $H$. Write $h_j(x,y)=\||U_jx|-|U_jy|\|_2$ for the surjective settings.

**Theorem.** Suppose there are closed subspaces $E_j$ with projections $R_j$, $F_j=E_j^\perp$, such that

1. $R_iR_j$ is compact for $i\ne j$.
2. With $V_j=U_j|_{F_j}$ and every fixed detector mask $a\in L^\infty$,
   $$
      V_j^* M_a V_j - \left(\int a\,d\mu_j\right)I_{F_j}
                         \text{ is compact}.                    \tag{C}
   $$

For $2\le m\le4$, in the orthogonal complement of **every** finite-dimensional subspace there are orthonormal pairs with $\max_j h_j$ arbitrarily small. In particular no finite stability constant works even on the unit sphere. The minimum within (1)–(2) is five, using the five-setting example of [issue 3574, Theorem 1 and Section 4](https://github.com/hmyuuu/OP/blob/de00dead34851150af188b8d5a829bd7d4f46414/problems/PC-090388-l2-pure-state-tomography/proof.md) for the upper bound. The lower bound here is independent of that construction.

Condition (C) requires only that every fixed measurable region receive its share of the intensity along weakly null unit vectors in $F_j$. The equivalence follows by testing indicators, simple approximation and polarization. In detail, convergence of all diagonal forms on weakly null unit vectors gives the same with limiting error zero for bounded weakly null vectors by normalization. Polarization controls pairings of two such sequences. Testing the image of a weakly null sequence against itself as second vector proves norm convergence to zero for the compressed difference operator.

The [example and comparison](examples.md) prove strict enlargement of the class in issue 3574. In particular no probability law for individual orthonormal sequences is assumed. The argument also differs from the [concentration split in the proposal](https://github.com/DelicateNorman/four-haar-bases/blob/c9b4d65794e42c45900d38006981fedbbba46d0e/proof.md) and the [conjugation obstruction in issue 3577](https://github.com/H-Freax/physics-commons-submissions/blob/f8d96f085aa4a47e3246238c176c7d30b3ae8617/PC-90388/submission/solution.md). There is no common real gauge assumption. We use the scalar equalization of issue 3574, building on Zhang and Cui's idea. The new point is to manufacture the Gaussian model again **after** the nonlinear corrections, using only (C). A central limit calculation just for an initial state would not suffice.

## 2. Linear and nonlinear steps in the arrays

Use the ordered arrays and seed of [arrays.md](arrays.md), which proves all the approximation assertions below. Take $N\to\infty$ with the number of rounds fixed. The seed is uniform on the complex unit sphere in dimension $M=N^3$. We work off the constant base, that is $P_0 x=0$. Fixed compact operators vanish there because the array has weak ultralimit zero. Consequently columns in the lifted $E_j$ are orthogonal to those in every other lifted $E_i$ and belong to every other lifted $F_i$. We use the version of admissibility allowing approximation in seed probability from the end of arrays.md.

**Initial columns.** At each label $j$ prepare two starting columns $f_{0,j,1}, f_{0,j,2}$ and one auxiliary column $b_j$. All three will be unit, orthogonal and supported at their own output on sets of limiting measure zero in the sense of concentrating sequences. For each label take an orthonormal list $v_{a,r,l,h}$ obtained by pulling back normalized indicators of disjoint sets by $U_j$ (type $a=1,2,3$, level $1\le r\le N$, seed coordinate $1\le l\le M$, index $h\ge1$). For each type use the vector

$$
      N^{-1/2}\sum_{r=1}^N\sum_{l=1}^M\zeta_l v_{a,r,l,i_r}.
$$

These columns have zero base, Lipschitz constant one and replacement seminorms $\sqrt{2/N}$. At fixed $N$ the union of the output supports tends to measure zero along the ordered indices. By uniform integrability from (C), proved in arrays.md, the input projections onto $F_j$ vanish in the array space. Indeed the largest restricted $L^2$ norm of $V_j$ on those sets tends to zero. Thus all columns lie in the required lifted $E_j$. At their own setting they are orthogonal in the limit to every bounded pointwise function, by Cauchy–Schwarz on the supports.

**Inductive rule.** Suppose the incoming columns at setting $j$ have labels other than $j$, are admissible, and have Gram matrix tending to identity in seed probability. Any square-integrable function of the corresponding independent standard complex Gaussians, equivariant under common phase and orthogonal to each linear coordinate, can now be realized to vanishing error at that setting by an admissible new column in $E_j$ off the base. More precisely use the bounded Lipschitz approximants, clipping and projections of Section 5 of arrays.md. Both removed projections have norm tending to zero in probability. The actual local image thus agrees in limiting $L^2$ approximation with the prescribed function of the actual incoming columns. Its inner products with the earlier local functions have their Gaussian limits by the joint array lemma and approximation. Its inner products with the initial local columns are zero in the limit by their concentrating supports, first for bounded approximants. The same works for finitely many such functions simultaneously. Incoming columns later added to the list do not change earlier functions, which simply ignore the extra arguments.

## 3. Gaussian prescription used in the induction

Here are details of the scalar rule to fix the moment requirements. We use [the equalizer of issue 3574, Section 1](https://github.com/OpenRSI-Foundation/physics-commons/issues/3574). Put $s=m-1$. For a previous equal-modulus pair $a$ of radius $A$, a fresh independent complex standard Gaussian pair $Z$ and an independent fair sign, one can choose a correction $W$ so that the pair $a+Z+W$ has equal moduli, and for each component

$$
 \mathbb E[W_i\mid a]=0,\quad
 \mathbb E[W_i\overline{Z_i}\mid a]=0,\quad
 \mathbb E[|W_i|^2\mid a]=1/s.                                \tag{1}
$$

The construction commutes with separate rotations of the two channels. Rotate the old entries to $A$. For trial radius $r$ let $X_i=r+g_i$ with independent rotated standard noises, $T_i$ of phase $X_i$ and common radius $(|X_1|+|X_2|)/2$. Set $L=\mathbb E|X_1|$, $u=\mathbb ET_1$, $J=\mathbb E|T_1|^2$, $B=\mathbb E[T_1\bar g_1]$, $V=J-u^2$. By independence and reflection these are real, with

$$
 u=(r+LL')/2,\quad J=(1+r^2+L^2)/2,\quad B=J-ru.
$$

For the last identity sum $T_i\bar X_i$ before taking expectations. Gaussian Poincaré gives $\operatorname{Var}|X_1|\le1/2$ and convexity gives $L'\ge0$. Thus
$2B-V=(r-u)^2+(1+L^2-r^2)/2\ge3/4$.
By Cauchy–Schwarz $B^2\le V\le2B-3/4\le4B^2/3$. In particular $1/2\le B\le3/2$. The continuous ratio $u/B$ starts at zero and exceeds or equals $r/3$. Select its first hit of $A$ (measurable by running maxima). Scale both $T_i$ by $(1+\eta c)/B$ with sign $\eta$ and $c\ge0$ chosen so $(1+c^2)J/B^2=A^2+1+1/s$. This is possible since $J/B^2=A^2+V/B^2\le A^2+4/3$. Rotate back and subtract $a+Z$ to get (1). At zero radius the hit is zero and the arbitrary phase convention cancels almost surely.

For a given output $j$ use the Gaussian of one incoming auxiliary $b_{j+1}$ (cyclic indices) to produce the signs. Its squared modulus has exponential law, so a uniform transform and binary digits give independent fair signs. Use no other information about that coordinate. At round $q=1,\ldots,R$ take
$Z_{q-1}=s^{-1/2}\sum_{l\ne j} G_{q-1,l}$, where $G_{p,l}$ are the Gaussian pairs for the incoming $f_{p,l}$ in this output model. Start from $a_0=0$, update $a_q=a_{q-1}+Z_{q-1}+W_q$, and prescribe the two local functions $\sqrt s W_q$ for $f_{q,j}$.

The signs are fresh relative to the past used by the update. Equation (1) gives unit local norms and orthogonality to the preceding corrections. The other-channel pairings vanish by separate rotational symmetry, which also gives conditional centering given the auxiliary variable. Each incoming constituent is its Gaussian regression on the sum plus an independent remainder, giving orthogonality to each of the linear incoming coordinates. Future inputs are independent in this model. Thus the functions satisfy the inductive rule. They are equivariant even when the auxiliary rotates, since only its modulus is used. All settings use the same seed, with no requirement of independence between settings. Only finitely many convergences in probability are used for each fixed $R$.

## 4. The witness

Sum the input pairs $f_{q,j}$ over all $0\le q\le R$ and all $j$, dividing by $\sqrt{m(R+1)}$. The Gram matrix tends to identity in probability. At each output, before division, the sum can be compared to the equal-modulus pair $\sqrt s\,a_R$ in its Gaussian model. The uncanceled terms are exactly the initial local pair and the incoming sum at round $R$. Their limiting norms per column are 1 and $\sqrt s$. To be precise, remove these two terms first. The modulus distance of the remaining sum tends to zero in probability by the joint array lemma on the incoming tuple and the induction. For fixed bounded Lipschitz approximants this follows by testing the squared modulus difference, truncating at large radius. The incoming linear coordinates have uniformly negligible squared tails by (C) and bounded norms. Then let the finitely many approximation errors tend to zero by the Lipschitz inequality for modulus. Hence the normalized pair has, with probability tending to one, all output distances at most

$$
                  \frac{2(1+\sqrt s)}{\sqrt{m(R+1)}}+o(1)
$$

in the sense of arbitrary fixed positive slack.

First choose $R$ large, then $N$ and a seed with the simultaneous inequalities and small Gram error. Pull back to ordinary representatives with arbitrary slack. Off-base arrays have negligible projections onto each prescribed finite-dimensional subspace. Project the two vectors away from that subspace and orthonormalize by their inverse Gram square root. These adjustments have arbitrarily small norm and change every modulus distance by at most the sum of the two norm changes. Their input quotient distance is now $\sqrt2$. This proves the theorem.

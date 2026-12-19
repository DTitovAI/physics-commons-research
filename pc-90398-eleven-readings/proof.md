# Eleven point readings control both full cubic strain profiles

Denis Titov · Independent researcher · [PC-90398](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90398)

## 1. The sampling theorem

Use the real symmetric trace-free Frobenius unit ball. For $a=[111]$ or $[136]$ (i.e. $(1,1,1)$ or $(1,3,6)$) let
$$
 L_a(P;z)=\frac1{24}\sum_{g\in G}\frac1{1+(z-a^tgPg^ta/(a^ta))^2}
$$
with $G$ the 24 proper signed permutations. Let $E$ be the maximum over the two axes of the uniform profile difference on $[-2,2]$, and $d=\min_g\|P-gQg^t\|_F$.

**Theorem.** Put $\lambda=2^{1/8}$ and for $j=0,\ldots,7$ set
$$
 (x_0,\ldots,x_7)=(-1/2,0,1/2,-7/4,-1,1,3/2,15/8),
 \qquad z_j=x_j+10^{-8}\exp(-\lambda^j).
$$
Read [111] at the first three positions and [136] at all eight. Let $E_{11}$ be the largest absolute difference at these eleven readings. There exists a finite constant independent of $P,Q$ such that
$$
 E_{11}\le E\le C E_{11}.
 \tag{1}
$$
This even holds uniformly for grids in a sufficiently small neighborhood of this grid. The size of that neighborhood and $C$ are not numerically estimated here. No claim of minimality is made.

In particular with $s=\max(\|P\|_F,\|Q\|_F)$ the established full-profile estimates $s^5d^4\lesssim E$ and $d^9\lesssim E$ carry over to point measurements, as do all sharp local powers for pairs and fixed references. See [Qian and Yu, #3528](https://github.com/OpenRSI-Foundation/physics-commons/issues/3528) and [Zhang and Cui, #3545](https://github.com/OpenRSI-Foundation/physics-commons/issues/3545). For those consequences we invoke their results. Sharpness transfers since $E_{11}\le E$. The contribution here is (1), including the control of arbitrarily small nonzero differences.

## 2. Reduction to a nonzero rational limit

The three values of the first scan control its full norm of difference by the [quartic certificate](quartic.md). This uses exact rational arithmetic. The eight positions are algebraically independent over the rationals. Indeed $X^8-2$ is Eisenstein at 2, so $1,\lambda,\ldots,\lambda^7$ are linearly independent over the rationals. Apply [Lindemann–Weierstrass](https://encyclopediaofmath.org/wiki/Lindemann_theorem) to their negatives. Nonzero rational rescaling and translation of each exponential preserve algebraic independence. The proof works for any eight algebraically independent positions in the window with the first three in the indicated perturbation intervals.

Suppose (1) fails. Choose pairs with $E>0$, $E_{11}/E\to0$. All limits below may be taken along subsequences. Normalize **both** profile differences by the same $E$. The first converges uniformly to zero. The second converges uniformly to a rational function $R(z)$ of norm one. To see compactness, multiply by the product of the 48 monic quadratic denominators, keeping repeats. This product is bounded above and below by positive constants on the window and converges after taking limits of the two tensors. The normalized numerator has fixed degree bound and bounded coefficients by polynomial interpolation. Extract a convergent coefficient subsequence. The numerator in the limit is nonzero. In particular $R(z_j)=0$ for all eight positions.

We show in each possible case that **a nonzero constant multiple** of $R$ is a rational function over a real field of transcendence degree at most seven over $\mathbb Q$. All coefficients in our model are rational. Any eight real zeros of such a function are algebraic over that field and cannot be algebraically independent over $\mathbb Q$. This will give the contradiction. Passing to a constant multiple saves one coefficient in the limiting direction.

## 3. The invariant coordinates used below

Put $p_i=P_{ii}$, $q=2(P_{23},P_{31},P_{12})$, $U=\sum q_i^2/3$, $y_i=q_i^2-U$, $W=q_1 q_2 q_3$. Write
$$
 (A,B,V,R_p,L,H)=\sum_i(p_i^2,y_i^2,p_i y_i,p_i^3,p_i^2 y_i,p_i y_i^2).
$$
The eight coordinates are $I=(U,W,B,A,V,R_p,L,H)$. The sum of $y_i^3$ is $3W^2-3U^3+3UB/2$.

We use two facts.

1. On the shell where the larger tensor norm is one, differences of $I$ are bounded linearly by the maximum discrepancy of center moments of orders 1–4 for [111], 1–9 for [136]. This is the invariant estimate of [Qian and Yu, §§1–2](https://github.com/QingyunQian/OpenProblemHunter/blob/a08a9a0a39f65cb2b406affed41487200d0dbec8/problems/PC-090398-strain-moments/proof.md). A separate [derivation](invariants.md) and [rational calculation](secants.md) are included. Any fixed center moment discrepancy is bounded by a constant times the corresponding full profile difference by polynomial interpolation and Laurent expansion as in [invariants.md](invariants.md). Consequently for the pair divided by $s>0$ the discrepancy of $I$ is $O(s^{-9}E)$. Where $s$ stays bounded below the original discrepancy is $O(E)$. Moreover $\Delta(U,W,B)=o(E)$ for our sequence by the first scan.
2. Every invariant polynomial with rational coefficients in $p,q$ is a polynomial over $\mathbb Q$ in $I$. Even-sign averaging leaves monomials in $q_i^2$ times either one or $W$. Permutation averaging then needs only sums of monomials in the paired slots $(p_i,y_i)$ over distinct indices. These reduce to products of single sums $\sum p_i^a y_i^b$ by inclusion-exclusion of coincident indices. To reduce the latter, apply the Newton recurrence for the three scalars $p_i+t y_i$ as a polynomial identity in $t$ and compare coefficients. Their first sum vanishes and the sums of orders two and three use only $I$. In particular the single-tensor numerator and denominator obtained by clearing the 24 factors of either scan separately are polynomial in $I,z$, since the group permutes those factors. The denominator never vanishes on the real window at an actual tensor.

The coordinates separate orbits. The three complex numbers $p_i+\mathrm i y_i$ have power sums through three determined by $I$, so a common permutation matches $p,y$. Then $U,W$ fix the magnitudes and product sign of $q$, including the case of a zero allowing a free sign choice.

## 4. Cases for the rational limit

**Positive limiting error.** If $E$ has positive limit, the first profiles agree at the limiting pair. By the quartic calculation we may align their $q$ triples by a single group action. Thus up to a scalar $R$ is a difference of two profiles defined by three common $q$ coordinates and two independent diagonal entries on each side. There are at most $3+2+2=7$ parameters.

**Vanishing error at a nonzero base.** The limiting coordinates agree by fact 1. Align the limits by a fixed group element so the tensors converge to one base $P_0$. Extract limits of the bounded differences $\Delta I/E$. Their first three entries vanish. By fact 2 and the ordinary first differential of the rational expression in $I$, $R$ is a linear combination of the five remaining partial derivatives at $I(P_0)$. This is legitimate even on the boundary of the set of possible invariants: the rational formula extends to a neighborhood since its denominator is nonzero on the window.

If any slots $(p_i,y_i)$ coincide at the base, equality of the two diagonal entries and equality up to sign of the corresponding $q_i$ leave at most three independent base coordinates. If at least two couplings vanish there are again at most three. Normalizing by one nonzero limiting coefficient leaves at most four independent ratios. Thus the field bound is $3+4=7$ in all these cases.

In the remaining case the slots are distinct and at most one coupling vanishes. Here the tensor coordinates themselves differ by $O(E)$ after the fixed alignment. Indeed the three complex roots above are simple with bounded local inverse derivative. Their coefficients differ by $O(E)$. Taking square roots of the nonzero squares is locally Lipschitz with the signs fixed near the base. If one component vanishes, use $W$ divided by the other two. Thus $R$ is now the ordinary directional derivative of the second profile in a nonzero limiting five-coordinate direction $v=\lim(P-Q)/E$.

Let $r$ be the number of distinct nonzero squared couplings at this base. The base needs at most $2+r$ independent parameters, since all couplings are zero or signed copies of $r$ representatives. The differential of $(U,W,B)$ annihilates $v$ and has rank at least $r$. In fact these invariants determine $\sum_i q_i^{2j}$ polynomially for $j=1,2,3$. Use the first $r$ sums and differentiate on one representative per group. The resulting matrix is Vandermonde in the distinct squares up to nonzero column and row factors. All its entries belong to the base field. The kernel therefore has dimension at most $5-r$ over that field. Up to rescaling the direction needs at most $4-r$ additional parameters by linear elimination. The total is at most six.

**Both tensors shrink to zero.** For any fixed $j>9$ the second-scan center moment difference satisfies
$$
 |\Delta \mu_j|\le C_j s^j\,s^{-9} E=o(E).
$$
Indeed the moment on the shell is polynomial in $I$ by fact 2, hence Lipschitz there in the invariant coordinates, and fact 1 controls their differences. This step allows the relative separation of the two shrinking tensors to be arbitrarily small.

The normalized differences of the moments of orders zero and one vanish identically by equal total weights and trace removal. For degrees 2 through 9 extract limits $c_j$ of $\Delta\mu_j/E$, bounded by the Laurent comparison. The rational limit has exactly the expansion
$$
 R(z)=\sum_{j=2}^9 c_j\frac{(-1)^j}{j!}\left(\frac{d}{dz}\right)^j\frac1{1+z^2}.
$$
To justify equality, compare Laurent coefficients at infinity, each depending on only finitely many center moments. They converge by the monic-denominator construction in §2. Expanding a translated Lorentzian as a formal series at infinity yields the displayed coefficients, and equality of Laurent series implies equality of rational functions. This avoids dividing a Taylor remainder independent of the separation by a potentially much smaller $E$. The eight coefficients, up to scale, again give at most seven parameters.

These cases exhaust the limits and prove (1). For robustness, the closure of normalized profile pairs is compact as in §2. The maximum sampled magnitude on that compact set has a strictly positive minimum. Joint continuity in functions and positions preserves a positive lower bound under all sufficiently small simultaneous perturbations. This also implies existence of nearby rational grids, without a precision guarantee. The same argument gives the result for almost every grid in the stated position ranges since algebraic dependence lies in a countable union of polynomial zero sets.

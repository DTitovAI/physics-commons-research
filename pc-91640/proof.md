# One fixed support suffices for local Rényi additivity

Denis Titov (DTitovAI) · [PC-91640](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91640) · Partial result

## 1. Statement

Let $1<p=2\alpha<2$ and $F(A)=\operatorname{Tr}(A^*A)^{p/2}$. On Hilbert–Schmidt unit vectors the entropy in the question is strictly increasing in $F$. Let $X,Y$ be unit local minima in complex matrix spaces $K,L$, respectively. All dimensions are finite.

**Theorem.** If every $A\in K$ vanishes on $\ker X$, then $X\otimes Y$ is locally minimizing on the full unit sphere of $K\otimes L$. There is no hypothesis on the supports or flat directions of the second factor. One can interchange the factors or take both adjoints.

More generally, with $P$ the projection onto $(\ker X)^\perp$, the following local test in just the first factor suffices:
$$
            F(AP)\ge F(X)\|A\|_{\rm HS}^p\quad(A\in K\text{ near }X).
 \tag{1}
$$
The norm on the right is that of the original matrix. Both original ranks can increase. Section 6 gives examples and a limitation.

Yang and Gour [YG] treat invertible representatives and, at arbitrary rank, quadratic growth in both factors. Soga [S] treats absence of common copies on either side and, in the rectangular theorem, a fixed support on the same side in **both** factors. Cao [C] allows an unrestricted partner when all regular flat directions in one factor are copies on one side. Qian [Q] gives amplification and reductions by removing transverse directions. Here one factor can have noncopy flat directions and the other can gain rank, with common copies present. The argument moves an entire family of copies and projects the discarded Schmidt modes against their gradients. A tangent estimate for the other factor avoids any uniform bound on an inverse power at a singular matrix.

## 2. Conventions and curvature facts

Delete the zero columns in $AP$ and denote the resulting space by $V$. The compression is injective on $K$: a nonzero kernel vector, orthogonal to $X$, could be added to $X$ in (1), a contradiction. Give $V$ the Hilbert norm pulled back from $K$, and use this norm, written $|\cdot|$, for first-factor inputs. The second space has the ordinary Hilbert–Schmidt norm, also written $|\cdot|$. Use the corresponding tensor Hilbert norm on inputs and $\|\cdot\|$ for ordinary Hilbert–Schmidt matrix estimates. All estimates here may depend on the fixed spaces. The compressed $X$ has full column rank. It suffices to prove the theorem with these input norms, since column compression of any joint matrix cannot increase any singular value.

Write $q=F(X), r=F(Y)$, $J(A)=A(A^*A)^{\alpha-1}$, with the power taken on the support and zero elsewhere. Then $J$ is continuous, $DF(A)[D]=p\operatorname{Re}\mathrm{Tr}(J(A)^*D)$, and stationarity gives $\mathrm{Tr}(J(X)^*D)=q\langle X,D\rangle_V$, and similarly for $Y$. Inner products are linear in the second variable.

We detail the curvature inputs of [YG, S, C] because the first input metric can differ from the output metric. For a matrix $A$ use singular bases, padding by zeros to square if needed, and write $\Delta_A D$ for the null-row, null-column block. If that block vanishes set
$$
 B_A(D)=\sum_{ij}\left(g(s_i,s_j)|D_{ij}|^2-e(s_i,s_j)\operatorname{Re}(D_{ij}D_{ji})\right),
 \quad
 g(s,t)=\frac{s^p-t^p}{s^2-t^2},\quad
 e(s,t)=\frac{s t^{p-1}-t s^{p-1}}{s^2-t^2}.
$$
Here $s_i$ are singular values, with continuous coefficients at equal positive arguments and double zeros omitted. Set $B_A=+\infty$ for a nonzero null-null block. For $A_n\to A,D_n\to D,t_n\downarrow0$,
$$
 \liminf_n\frac{F(A_n+t_n D_n)-F(A_n)-t_n DF(A_n)[D_n]}{\alpha t_n^2}
 \ge B_A(D).
 \tag{2}
$$
This is [S, moving-base lemma]. In the Hermitian dilation truncate the second derivative of $|x|^p$ at height $N$ and integrate twice. The discarded part has convex trace and nonnegative tangent remainder. Apply the smooth trace Hessian to the retained part, first passing to the sequence limit and then increasing $N$. Its coefficients are divided differences of the first derivative. In the limit the paired entries give $g,e$, and the double zero coefficient diverges. The ordinary fixed-ray expansion on $\Delta_A D=0$ has coefficient $\alpha B_A(D)$ [YG, (41)]. These statements are about outputs.

For mixed inputs $D\in(V\ominus\mathbb C X)\otimes(L\ominus\mathbb C Y)$,
$$
 B_{X\otimes Y}(D)\ge qr |D|^2.
 \tag{3}
$$
In the equality case all first Schmidt vectors of $D$ of positive weight are left copies of $X$, and all corresponding second vectors are left copies of $Y$. A left copy $C$ of $X$ means $|C|=1,\ X^*C=0,\ C^*C=X^*X$. A family of input-orthonormal copies satisfies $C_i^* C_j=\delta_{ij} X^*X$ and
$$
             \mathrm{Tr}(J(C_i)^*D)=q\langle C_i,D\rangle_V
                 \quad (D\in V).
 \tag{4}
$$
The corresponding facts hold in $L$.

Here are details of (3). Finite curvature forces both individual null-null blocks to vanish under slicing [YG, (42)]. Restrict to the resulting factor tangent spaces with input-orthonormal bases. There the forms $B_X-q|\cdot|^2$ and $B_Y-r|\cdot|^2$ are $z^*D_i z-\operatorname{Re} z^t Z_i z$ with $D_i$ Hermitian and $Z_i$ symmetric. Each is nonnegative by (1) or local minimality and the fixed-ray expansion. Varying phase gives $|z^t Z_i z|\le z^*D_i z$. By the scalar comparison [YG, Lemma 6, (43)] on paired entries, with $v$ the mixed coefficient vector, the left minus right side of (3) is at least
$$
 v^*(D_1\otimes D_2+r D_1\otimes I+q I\otimes D_2)v
                 -\operatorname{Re}v^t(Z_1\otimes Z_2)v .
$$
The last term in absolute value is bounded by the $D_1\otimes D_2$ term [YG, Lemma 7], by rescaling the symmetric forms by $(D_i+\varepsilon I)^{-1/2}$ and taking the limit. This computation uses the input norm only in the scalar subtractions.

At equality $v$ lies in $\ker D_1\otimes\ker D_2$ and every scalar comparison gap vanishes. On the joint positive block the skew-Hermitian part vanishes by the strict inequality [YG, (26)]. The symmetric tensor term, now zero, is there a sum of positive $e e$ weights times squared moduli, and is zero off that block. Hence the entire positive block vanishes. At a single zero the comparison is strict if the other pair of factor arguments is positive, since $g(s,t)<s^{p-2}$ for $s,t>0$. The only remaining entries have null rows in both factors and positive columns in both, or the reverse [C, §3]. The reverse is absent since $X$ has full column rank. Each first Schmidt vector $C$ thus has $X^*C=0$ and $\mathrm{Tr}((X^*X)^{\alpha-1}C^*C)=q$. Along the normalized line through $X$ in this direction the column Gram is a convex combination of $X^*X$ and $C^*C$. The derivative in the mixing probability at zero vanishes. Strict trace concavity and local minimality force equality of the two Grams. For the second factor this argument is on the positive column support, since the surviving slices have no other columns. The argument applies to any unit combination in each slice space. For any family of left copies, the individual positive semidefinite $D_i$ also kills each copy by the same fixed-ray test in both phases. Polarization gives the asserted orthogonality of the column frames. Each nearby normalized combination with the base is itself minimizing, with the same column Gram. Stationarity there and subtraction give (4).


## 3. Two estimates on stacks of matrices

Here all limits are along sequences in fixed dimensions. In the first space take input-orthonormal $A_i$ with $A_0=U\to X$, weights $s_i>0$ decreasing, $\sum s_i^2=1$, $s_0\to1$. Set $S=U^*U$,
$$
 G=\sum_i s_i^2 A_i^*A_i,\quad
 g_1=\operatorname{Tr}G^\alpha-q .
$$
Then
$$
 g_1\ \ge\ c\sum_{i>0}s_i^2
       \left(\|A_i^*A_i-S\|^2+\sum_{j<i}\|A_j^*A_i\|^2\right).
 \tag{5}
$$
For a proof, decompose the diagonal matrix with entries $s_i^2$ as a positive sum of rank-one matrices from coefficient vectors close in projective space to $e_0$. Use the following fixed finite tests:
$e_0$, $e_0+\delta z e_i$, $e_0+\delta z e_i+\delta w e_j$ for $0<j<i$, with $z,w$ independent fourth roots of unity. Normalize the test vectors, with fixed $\delta>0$ small enough for all tests to be local at $X$. Give each test involving index $i$ as largest index total weight $\kappa s_i^2$ per phase-averaged group, $\kappa>0$ sufficiently small. The averaged projectors are diagonal and cannot exhaust even half the budget at any index by monotonicity of the weights. Each remaining diagonal entry at $i>0$ is realized with the corresponding one-index group using some of the remaining budget at zero. This costs at most $\delta^{-2}\sum_{i>0}s_i^2=o(1)$ there. Use $e_0$ for the rest, of weight bounded below.

The resulting output Grams have mean $G$ and each power trace is at least $q$. On a bounded positive cone the trace power is strongly concave in Hilbert–Schmidt norm, by the scalar second derivative bound and trace concavity (add a small multiple of the trace square). Thus $g_1$ dominates a constant times their weighted squared distances to $G$. The test at zero controls $\|S-G\|^2$. In each one-index group averaging isolates the diagonal difference from $S$ up to a fixed nonzero factor. The phase coefficients isolate $A_0^*A_i$ and, in the two-index tests, $A_j^*A_i$. Cauchy–Schwarz for these finite averages proves (5).

For the second estimate let $C_0\to Y$, $C_i\to0$ for $i>0$ in $L$ and put
$$
 H=\sum_i C_i^* C_i,\quad h=\operatorname{Tr}H,\quad
 g_2=\operatorname{Tr} H^\alpha-r h^\alpha .
$$
Even with changing rank, $g_2\ge0$ and
$$
 \mathrm{Tr}(H^{\alpha-1} C_i^*C_j)
       =r h^{\alpha-1}\langle C_i,C_j\rangle+O(g_2).
 \tag{6}
$$
To see this, for any Hermitian coefficient matrix $T$ in a fixed small ball about the identity take $H_T=\sum T_{ij} C_i^* C_j$, $h_T=\operatorname{Tr} H_T$. Both $H_T$ and $H$ have the same kernel. Factor $T$ into a sum of rank-one projectors with weights absorbed into the vectors by taking a square root applied to a fixed orthonormal basis whose first coordinates are all nonzero. The associated combinations of the $C_i$ tend projectively to $Y$ uniformly. Hence
$\operatorname{Tr}H_T^\alpha\ge r h_T^\alpha$
by concavity applied to the trace-normalized Grams. The tangent majorant at $H$ on its support is
$$
 \operatorname{Tr} H_T^\alpha\le
 \alpha\operatorname{Tr}H^{\alpha-1}H_T+(1-\alpha)\operatorname{Tr}H^\alpha.
$$
For (6) apply this to $T$ **rescaled to trace output $h$**, i.e. $hT/h_T$. It yields
$\mathrm{Tr}(H^{\alpha-1}H_T)-r h^{\alpha-1} h_T\ge -C g_2$.
This real linear functional of $T$ equals $g_2$ at the identity. Testing opposite perturbations from the identity in a Hermitian basis bounds all its coefficients by $C' g_2$, proving (6). No power of the smallest positive eigenvalue is needed.

## 4. Move one copy frame and discard the other Schmidt modes

Suppose there is a sequence tending to $X\otimes Y$ with $F(Z)<qr|Z|^p$. Take Schmidt decompositions in the **input** Hilbert spaces, passing to a fixed number of nonzero terms and converging orthonormal frames. Fix phases so the leading pair tends to $X,Y$. Keep the leading index 0 and all other indices for which **both** limiting vectors are left copies of the respective base. Call this set $I$ and the discarded set $J_0$. Scale the entire input so the squared weights of the kept terms sum to one:
$$
 Z=\sum_{i\in I} s_i A_i\otimes B_i+
       \sum_{j\in J_0} t_j A_j\otimes B_j,\qquad
 \tau^2=\sum_{j\in J_0} t_j^2,\qquad |Z|^2=1+\tau^2 .
$$
Use decreasing order within $I$ in (5). With $S,G,g_1$ as there, construct ordinary matrices $P_i$ with
$$
 P_0=U,\qquad P_i^*P_l=\delta_{il}S,\qquad
 D_i=A_i-P_i\to0,\qquad
 e^2:=\sum_{i\in I} s_i^2\|D_i\|^2\le Cg_1 .
 \tag{7}
$$
Indeed project each $A_i$ off the previous column frames and polar-normalize the result to column Gram $S$. The limiting frames are mutually orthogonal by §2, and $S$ stays uniformly positive. The correction is bounded by a constant times
$\|A_i^*A_i-S\|+\sum_{l<i}(\|A_l^*A_i\|+\|D_l\|)$,
by the projection formula and smoothness of the inverse square root near the limiting positive Gram. Induction, monotone weights and (5) give (7). These ideal copies need not lie in $V$.

For $j\in J_0$ choose
$$
 E_j=A_j-\sum_{i\in I} a_{ij} A_i,\qquad
            \operatorname{Tr}J(P_l)^*E_j=0\quad(l\in I).
$$
The coefficient matrix tends to $qI$ and the right sides tend to zero by (4), so $a_{ij}=o(1)$. Set
$$
 C_i=s_i B_i+\sum_{j\in J_0}a_{ij}t_j B_j,\quad
 Z_0=\sum_{i\in I} P_i\otimes C_i,\quad
 R=\sum_{i\in I}D_i\otimes C_i+\sum_{j\in J_0} t_j E_j\otimes B_j.
$$
Thus $Z=Z_0+R$, and in (6) $\langle C_i,C_l\rangle=s_i^2\delta_{il}+o(\tau^2)$, $h=1+o(\tau^2)$, by orthogonality. Here errors denoted $o(\tau^2)$ vanish when $\tau=0$.

Set $b^2=e^2+\tau^2$. We may assume $b>0$ since otherwise $F(Z)=F(U)\operatorname{Tr}H^\alpha\ge qr$. We have $R=O(b)$ and $Z_0\to X\otimes Y$. Its column Gram is precisely $S\otimes H$. Consequently $J(Z_0)=\sum_i J(P_i)\otimes C_i H^{\alpha-1}$. The discarded terms in $R$ make **zero** contribution to $DF(Z_0)[R]$. The other terms use (6) and $\max_i\|D_i\|\to0$, giving
$$
 F(Z_0)+DF(Z_0)[R]
 = r F(U)+F(U)g_2+
 p r\sum_i s_i^2\operatorname{Re}\mathrm{Tr}(J(P_i)^*D_i)
                 +o(b^2+g_2).
 \tag{8}
$$
Here $F(U)=\operatorname{Tr}S^\alpha$. On the first side only, Taylor expansion at the uniformly positive $S$ gives
$$
 q+g_1=F(U)+p\sum_i s_i^2\operatorname{Re}\mathrm{Tr}(J(P_i)^*D_i)
   +\alpha\sum_i s_i^2\operatorname{Tr}(S^{\alpha-1} D_i^*D_i)+o(b^2).
 \tag{9}
$$
Indeed $\|G-S\|\le C e(\sum_{i>0}s_i^2)^{1/2}=o(b)$ since $D_0=0$.


## 5. The remaining curvature

Pass to limits $s_iD_i/b\to M_i$, $t_j/b\to d_j$. Use a prime for a limiting Schmidt vector. Then
$$
 R/b\to N+W,\qquad N=\sum_{i\in I,\ i>0} M_i\otimes B_i',
 \qquad W=\sum_{j\in J_0} d_j A_j'\otimes B_j'.
$$
Indeed the extra terms in $C_i$ cost $o(\tau)$ and $E_j-A_j=o(1)$. All columns of the compressed first space are supported at $X$. The $B_i'$ in $N$ have only null rows and supported columns at $Y$. Thus $N$ is regular at $X\otimes Y$, with only null rows and supported columns. If $W$ is irregular, (2) gives infinite limiting lower curvature. Otherwise
$$
 B_{X\otimes Y}(N+W)=
 r\sum_{i>0,\ i\in I}\operatorname{Tr}((X^*X)^{\alpha-1}M_i^*M_i)
                      + B_{X\otimes Y}(W).
 \tag{10}
$$
In fact the bilinear $e$ term against $N$ vanishes. On its entries the $g$ weight is the positive column singular value raised to $p-2$. The second-factor weighted inner products are therefore $\mathrm{Tr}(J(B_i')^*B_l')=r\delta_{il}$ for all Schmidt indices $l$, by (4). This proves (10) even though $M_i$ need not belong to the input space.

For $W\ne0$, (3) is strict: the terms with $d_j>0$ give a Schmidt decomposition of $W$, and no discarded index has both limiting vectors left copies. In particular degeneracy of Schmidt coefficients does not affect the argument, since the equality assertion concerns the entire slice spaces.

Combining (2), (8), (9), (10) and $(1+\tau^2)^\alpha=1+\alpha\tau^2+o(b^2)$, we obtain along the subsequence
$$
 F(Z)-qr|Z|^p\ \ge\
 r g_1+F(U)g_2+\alpha b^2
       \left(B_{X\otimes Y}(W)-qr\sum_{j\in J_0}d_j^2\right)
                    -o(b^2+g_2).
$$
In the infinite case one may replace the parentheses by any fixed positive number eventually. If $\sum d_j^2>0$, strictness absorbs the error. Otherwise $e^2/b^2\to1$ and (7) does so. Both alternatives contradict the chosen strict decrease.

## 6. Examples and scope

Here is a pair with genuine flat directions outside the one-sided copy spans. First use six rows and two columns, with three two-row blocks. Put $D=\mathrm{diag}(4/5,3/5)$, $X=(D,0,0)^t$ and $L_X=(0,D,0)^t$ in block-column notation. The third generator $A$ stacks the blocks
$$
 \begin{pmatrix}0&1/5\\1/5&0\end{pmatrix},\quad
 \begin{pmatrix}0&3/25\\-4/25&0\end{pmatrix},\quad
 \mathrm{diag}(\sqrt{584}/25,\sqrt{591}/25).
$$
Then $A^*A=I$. For $X+z L_X+tA$ let $w=1+|z|^2$, $u=|t|^2$, $a=4/5,b=3/5$, $\delta=a^2-b^2$. Its Gram has diagonal $wa^2+u,wb^2+u$. Its off-diagonal entry is
$$
 d=(4t+3\bar t)/25+12(\bar z t-z\bar t)/125 .
$$
Thus $|d|^2\le\delta^2 wu$ by Cauchy–Schwarz: the real part is $\delta\operatorname{Re}t$ and the imaginary part is bounded by $|\operatorname{Im}t|/25+(24/125)|z|\,|t|$, with $1/25^2+(24/125)^2<\delta^2$. The Gram determinant minus $a^2b^2(w+2u)^2$ is $\delta^2 u(w+u)-|d|^2\ge0$. The power trace at fixed trace in size two is increasing in the determinant by concavity. This proves minimality for all the stated orders, and the excess on the normalized real $t$ line at $z=0$ is of order $t^4$. $X^*A\ne0$, so this is a noncopy flat direction.

For the partner use **the first minimum of Cao [C, §6]**. We recall the example in our notation, including the estimate that will test compression. The normalized four-by-three matrices are
$$
 Y=\frac1{\sqrt2}\binom{[I_2\ \ 0]}{[0\ \ 0]},\quad
 L_Y=\frac1{\sqrt2}\binom{[0\ \ 0]}{[I_2\ \ 0]},\quad
 B=\frac1{\sqrt2}\binom{[0\ \ e_1]}{[E_{21}\ \ 0]}.
$$
In $Y+zL_Y+tB$ the first two columns, apart from the scale, are the graph of $zI_2+tE_{21}$. The third has distance comparable to $|t|\sqrt{|z|^2+|t|^2}$ from this graph: use the bounded triangular row operation subtracting the graph map on the lower rows and eliminate the top entry by a column operation. Both operations and their inverses are uniformly bounded. Hence this is also the scale of the small singular value. After normalization the two large squared singular values differ from $1/2$ by $O(|t|(|z|+|t|))$. Indeed the leading two-column Gram deviates from $(1+|z|^2)I_2$ before scaling by this order, and adding the third column changes the row Gram by $O(|t|^2)$. Their sum differs from one by the square of the small value. Their power sum thus changes by $O(|t|^2(|z|^2+|t|^2))$ by Taylor's theorem. The positive small-value contribution dominates whenever $t\ne0$ near zero. This gives a singular minimum with a noncopy flat direction $B$, with rank increasing to three. In particular compressing this partner to its first two columns does **not** pass (1): at $z=0$ its compressed power changes by $\alpha r |t|^2/2+O(|t|^4)$ while the required increase is $\alpha r |t|^2+O(|t|^4)$.

Both inputs have a left copy. The first factor of this example has fixed column support. In this six-by-two / four-by-three pair the initial spaces in [Q, §3] are already the entire two input spaces: $X,L_X,A$ and $Y,L_Y,B$ each consist of a base and two zero-curvature directions. Thus the projected ternary iteration itself removes nothing. Neither three-dimensional input is a nontrivial full rectangular amplification: by dimension it would have to be a row or column of three multiples of a single matrix. Then its unit power trace would be constant, contradicted by the respective $t$ lines. The example is intended to separate these stated tests, without excluding other ways to prove this particular instance.

**Extension.** To make **both** ranks variable, pad the first space to nine rows and three columns with zeros. Adjoin a generator supported on the last three rows with block $\mathrm{diag}(1,1,\varepsilon)$, $\varepsilon>0$ small. For fixed $\alpha$, choose $\varepsilon$ with $2>q(2+\varepsilon^2)^\alpha$, possible since $q<2^{1-\alpha}$. The compressed Gram adds $|v|^2 I_2$ for coefficient $v$. The functional $(\operatorname{Tr}G^\alpha)^{1/\alpha}$ is superadditive on positive matrices by homogeneity and trace concavity, so (1) still holds, including the cost of the deleted column. This illustrates the scope of the criterion without asserting necessity.

Taking two copies of the **second** partner shows why this proof alone does not settle the question. For its row compression at $z=0$, only the third-column entry of $B$ remains and the same deficient quadratic coefficient results. Neither orientation passes (1). This is a limitation of the sufficient condition, not an example of entropy decrease.

There is an immediate way to combine the criteria. In the original Hilbert–Schmidt geometry, first apply [Q, §3] to one factor. If its stabilized subspace passes (1), apply the present theorem there with the other factor unrestricted, then lift by [Q]. The projection in (1) acts on matrix columns, whereas [Q] reduces the input subspace.

## References and attribution

- [YG] S. Yang and G. Gour, [The One Half Threshold for Local Additivity of Rényi Output Entropy](https://arxiv.org/abs/2612.06433), Lemmas 6–7, Theorems 11 and 15, §VI. [Problem proposal by Xiaotian Li](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993).
- [S] Y. Soga, [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156), [main proof](https://github.com/gawakkyu0603-bit/physics/blob/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/proof.md), [moving estimate](https://github.com/gawakkyu0603-bit/physics/blob/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/lower.md) and [rectangular proof](https://github.com/gawakkyu0603-bit/physics/blob/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/rectangular/proof.md).
- [C] H. Cao, [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187), [copy spaces and mixed curvature](https://github.com/gitchw/physics-commons-contributions/blob/3e41f18ffa8320c6cca44838c3546a330c539938/pc91640/proof.md). The weighted averaging here builds on the conditional Gram argument of §5.
- [Q] Q. Qian, [#16577](https://github.com/OpenRSI-Foundation/physics-commons/issues/16577), [amplification and transverse reduction](https://github.com/QingyunQian/OpenProblemHunter/blob/9302f3447bc3282fa37442e482ebb2e86a671db4/problems/quantum-information/PC-091640-renyi-local-core-reduction/submission/solution.md).


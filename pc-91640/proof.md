# Tensor products of singular Rényi minima with scalar support compressions

Denis Titov (DTitovAI) · [PC-91640](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91640) · Partial result

## 1. What is proved

Let $1/2<\alpha<1$. For a nonzero finite rectangular matrix $A$ set
$$
 \Phi_\alpha(A)=\frac{\operatorname{Tr}(A^*A)^\alpha}
                         {(\operatorname{Tr} A^*A)^\alpha}.
$$
Its logarithm divided by $1-\alpha$ is the entropy on normalizing the input. All input spaces are complex linear. Work in singular bases and allow rescaling of the matrices. Suppose the base of each factor has equal positive singular values, so after rescaling it is
$$
 X=\begin{pmatrix}I_r&0\\0&0\end{pmatrix},\qquad r\ge1.
$$
The lower right corner maps the right null space into the left null space. Say the space has **scalar support compression** if every upper left block is scalar times $I_r$. Say it **splits the null corner** if taking just the lower right block and putting zeros everywhere else preserves the input space.

**Theorem.** Take any fixed finite number of local minima at order $\alpha$, one in each input space. For each factor assume one of the following, independently of the others.

1. The input space splits the null corner.
2. It has scalar support compression, and the same point is a local minimum at some order $\alpha<\beta<1$.
3. It has scalar support compression and $\alpha$ is irrational.

Then their product is a local minimum on the **entire tensor input space**. In a neighborhood, equality holds exactly when the rank has not increased. In fact the excess in $\Phi_\alpha$ is bounded above and below by positive constants times the $2\alpha$ power of distance to matrices of rank at most the base rank, in the ambient Hilbert–Schmidt metric on normalized inputs. These neighborhoods and constants may depend on all the spaces and the order.

In item 1 scalar support compression follows from local minimality. The result allows changing both supports, simultaneous left and right copies, and additional flat directions in every factor. It also covers the product of two instances of the singular example from Cao used in §6 of [5]. No claim is made for arbitrary unequal nonzero singular values, or all rational orders in the nonsplit scalar case. The problem on the card remains open in this proof.

## 2. The one-factor estimate

Write $\operatorname{dev} M=M-(\operatorname{Tr}M/r)I_r$ on size $r$. Use the Hilbert–Schmidt norm, with constants depending on dimensions. In the scalar chart rescale the top block to $I_r$ and set
$$
 A=\begin{pmatrix}I_r&R\\ L&N\end{pmatrix},\qquad
 S=N-LR,\qquad P=I_r+L^*L,\quad Q=I_r+RR^* .
$$
Our sufficient condition is
$$
        \|\operatorname{dev}(P Q)\|=o(\|S\|^\alpha)\quad(A\to X).
        \tag{1}
$$
At a zero right side we require a zero left side. Equivalently the inequality with an arbitrary positive constant multiplying $\|S\|^\alpha$ holds sufficiently near the base. The key is that (1) itself is preserved by products.

Here are the estimates relating (1) to entropy. A matrix near $X$ has $r$ large squared singular values $\lambda_j$ close to 1. Denote their mean by $\bar\lambda$, their Euclidean spread by $e=(\sum_{j\le r}(\lambda_j-\bar\lambda)^2)^{1/2}$, and the Euclidean norm of the remaining **singular values** by $s$. For any fixed $0<\gamma<1$, near $X$ there are positive constants such that
$$
 c_1s^{2\gamma}-C_2e^2\ \le\
 \Phi_\gamma(A)-r^{1-\gamma}\
 \le C_1s^{2\gamma}-c_2e^2.                              \tag{2}
$$
Indeed the large power sum differs from $r\bar\lambda^\gamma$ by a negative quantity comparable in magnitude to $e^2$ by Taylor expansion and strict concavity. The tail power sum lies between $s^{2\gamma}$ and a dimension constant times that value. Changing the denominator from $(r\bar\lambda)^\gamma$ to $(r\bar\lambda+s^2)^\gamma$ costs $O(s^2)$, absorbed by the tail.

In our chart $s\asymp\|S\|$: multiply by the bounded invertible triangular elimination factors to obtain $\operatorname{diag}(I_r,S)$, and use the distance to rank at most $r$ given by singular-value truncation. Replacing $N$ by $LR$ changes each large squared singular value by $O(\|S\|)$. For the replacement matrix $\binom{I}{L}(I\ \ R)$ these values are the eigenvalues of $P^{1/2}QP^{1/2}$, similar to $P Q$ with bounded condition number. Thus
$$
 e\le C(\|\operatorname{dev}(P Q)\|+\|S\|),\qquad
 \|\operatorname{dev}(P Q)\|\le C(e+\|S\|).
$$
Local minimality at $\gamma$ implies $\|\operatorname{dev}(P Q)\|=O(\|S\|^\gamma)$. Conversely (1) implies the two-sided excess estimate at $\alpha$ by (2). Rescaling between the chart and normalized inputs changes the tail size by a bounded positive factor. This proves sufficiency and the implication of item 2.

**Split case.** For any direction $U$ with lower right block zero, $X+tU$ has $s=O(t^2)$ by elimination with invertible top block, for real $t$. Its spread is $O(|t|^{2\alpha})=o(|t|)$ by (2). The first-order splitting of the large squared singular values is given by $U_{11}+U_{11}^*$. For instance, in the Gram matrix an off-diagonal block of order $t$ changes the eigenvalue equation near one only by $O(t^2)$ after eliminating the other block. Hence that Hermitian part is scalar. Applying the same argument to $\mathrm i U$ shows $U_{11}$ scalar. The splitting assumption allows subtraction of the lower right block of any direction, proving the scalar assertion.

Let $\mathcal N$ be the available space of lower right blocks and $d(L,R)=\operatorname{dist}(LR,\mathcal N)$. For each available pair $(L,R)$ near zero choose $N$ to realize this distance. It is small and admissible independently. Then
$$
 \|\operatorname{dev}(L^*L+RR^*+L^*L RR^*)\|\le C d(L,R)^\alpha .
$$
For pairs of joint norm one apply this to two different fixed small positive multiples. The distance scales quadratically. Inverting the two-by-two scalar system bounds each homogeneous term, after taking its deviator, by $C' d(L,R)^\alpha$ on the unit sphere. Scaling down by $a$ costs at most $C'' a^{2-2\alpha}$ relative to the scaled distance to the power $\alpha$. This tends to zero, giving (1) since $d(L,R)\le\|S\|$. Zero pairs pose no problem.

**Irrational case.** In a fixed sufficiently small closed ball in the chart take the maximum $f(x)$ of $\|\operatorname{dev}(P Q)\|$ under $\|S\|\le x$. Its graph is semialgebraic by the Tarski–Seidenberg theorem (projection and Boolean operations on real polynomial inequalities), since both norms have polynomial squares and no entropy enters the definition. We have $f(x)=O(x^\alpha)$. If it were not little-oh, there would be a positive sequence tending to zero along which $f(x)/x^\alpha$ tends to a finite nonzero constant. Some fixed nonzero polynomial must vanish on an infinite subsequence of these graph points: in a finite sign description at least one such polynomial vanishes at each point since the graph has no interior. But the nonzero monomials $x^i f(x)^j$ have distinct orders $i+\alpha j$ for irrational $\alpha$, so the lowest term cannot cancel. This proves (1).

## 3. Product chart and its slices

Use subscripts $A,B$ for two factors with scalar support compression satisfying (1). Order rows and columns by the two support labels, $00,10,01,11$, where 1 means outside the support. For a joint input $Z$ near the product, the $00,00$ block is scalar. Normalize it to the identity. Contracting with normalized top trace on the other factor gives chart matrices $A,B$. In
$$
 Z=A\otimes B+M
$$
the tensor $M$ lies in the tensor product of the kernels of the two top traces. Indeed these contractions annihilate $M$ and the tensor product decomposes using the two scalar functionals. Every slice of $M$ on either side has top block zero. Label the three other block maps on each factor by $L,R,N$ as above. Write $M_{LR}$, for instance, for taking the first $L$ block and second $R$ block, arranged in tensor row and column order.

Put $D=M_{LL}$ and $E=M_{RR}$. The joint column below the pivot and row beside it are
$$
 L_Z=\begin{pmatrix}L_A\otimes I\\ I\otimes L_B\\ L_A\otimes L_B+D\end{pmatrix},
 \qquad
 R_Z=( R_A\otimes I,\ I\otimes R_B,\ R_A\otimes R_B+E ).
$$
Let $\epsilon=\|S_Z\|=\|N_Z-L_Z R_Z\|$. Comparing the $10,10$ and $01,01$ blocks of this residual gives $\|S_A\|,\|S_B\|\le\epsilon$. The two crossed blocks give $\|M_{LR}\|,\|M_{RL}\|\le\epsilon$. From the $11,10$ and $11,01$ blocks we get
$$
 M_{NL}=D(R_A\otimes I)+O(\epsilon),\qquad
 M_{LN}=D(I\otimes R_B)+O(\epsilon).                       \tag{3}
$$
For instance the first residual block is $S_A\otimes L_B+M_{NL}-D(R_A\otimes I)$. The adjoint relations hold for $E$. We need no bound on the $11,11$ block beyond its inclusion in $\epsilon$.

**Slice estimate.** Fix a matrix entry functional in the $L$ block of the second space. Contracting $M$ gives a first-space direction $V\to0$ with blocks
$$
 V_{11}^{\rm top}=0,\qquad L_V=D_j,\qquad
 R_V=O(\epsilon),\qquad N_V=D_j R_A+O(\epsilon),
$$
where $D_j$ is the corresponding first-side slice of $D$. This is precisely (3) and the crossed block estimate. Any fixed linear combination of these directions has the same estimates. For each fixed complex $z$, $A+zV$ stays in the chart and
$$
 S_{A+zV}=S_A+z(N_V-D_j R_A-L_A R_V)-z^2D_jR_V=O(\epsilon).
$$
In (1) at $A+zV$ the right Gram can be replaced by $Q_A$ at cost $O(\epsilon)=o(\epsilon^\alpha)$. The result is
$$
 \operatorname{dev}\big[(I+(L_A+zD_j)^*(L_A+zD_j))Q_A\big]
             =o(\epsilon^\alpha).
$$
Use $z=0,1,-1,\mathrm i,-\mathrm i$ to extract the coefficients of $z,\bar z,|z|^2$ and then polarize in the slices. Thus **every** matrix
$$
      U^* V' Q_A,\qquad U,V'\in\{L_A,D_1,D_2,\ldots\},
      \quad\text{at least one a slice},
      \tag{4}
$$
is scalar modulo $o(\epsilon^\alpha)$, meaning that its deviator has that bound. The notation $V'$ denotes a block here. All tests are finite. This argument avoids inverting any small singular values or dividing by the size of a slice. If $\epsilon=0$, the slice residuals vanish exactly, giving the same conclusions with zero errors.

## 4. Combining the two sides

Set $P_0=P_A\otimes P_B,\ Q_0=Q_A\otimes Q_B$. Directly,
$$
 P_Z-P_0=D^*D+D^*(L_A\otimes L_B)+(L_A\otimes L_B)^*D.
$$
Expand $D=\sum_j D_j\otimes e_j$ in the fixed matrix units of the second $L$ block. By (4), in $(P_Z-P_0)Q_0$ every first tensor coefficient is scalar up to $o(\epsilon^\alpha)$, and every second coefficient is bounded. So the full expression is of the form $I\otimes T+o(\epsilon^\alpha)$. Repeating the slice argument from the other side, the **same** expression is $T'\otimes I+o(\epsilon^\alpha)$. Taking normalized partial trace over the first side shows $T$ is scalar up to that error. Hence $P_Z Q_0$ is scalar modulo $o(\epsilon^\alpha)$ since $P_0 Q_0$ is so by the two individual tests.

Apply this to adjoints, which preserve the residual norm and interchange $P,Q$ with $QP=(PQ)^*$. After taking adjoints back we have $P_0 Q_Z$ scalar to the same accuracy. Finally
$$
          P_Z Q_Z=(P_Z Q_0)(P_0 Q_0)^{-1}(P_0 Q_Z).
$$
The three factors tend to the identity. This proves (1) on the product, including at exact zero residual. Its scalar support compression is automatic. Induction now proves the theorem for any fixed finite number of factors without assuming that the intermediate spaces split the null corner.

## 5. Scope tests and relation to earlier submissions

**A four-dimensional input in each factor.** Use two-by-two blocks, $X$ as above, and
$$
 A=\begin{pmatrix}I_2&R\\ L&0\end{pmatrix},\quad
 L=zI_2+aE_{21},\qquad R=wI_2+aE_{12}
$$
in the chart (allow any scalar top block in the space). Then
$$
 LR=zwI_2+zaE_{12}+waE_{21}+a^2 E_{22}.
$$
Thus $|a|^2, |za|, |wa|, |zw|$ are all $O(\|LR\|)$ even for complex parameters. The nonscalar parts of $P,Q$ are $O(\|LR\|)$, giving (1) directly at every order under consideration. The $z,w$ directions are isometric copies on opposite sides. Along the $a$ direction the excess has exact order $|a|^{4\alpha}$ by the two-sided estimate. It is flat to second order and outside their span. This space admits both copies but lacks their bottom-right grid block. The product of two such spaces, and all their finite powers, satisfy the conclusion. In fact every orthogonal input direction has zero second variation, since the tail and graph defect on a fixed line are $O(|a_{\rm line}|^2)$.

**The earlier obstruction to direct compression.** With two top rows and columns take instead $L=zI_2+a E_{21}$, $R=a e_1$, $N=0$ as in [3, §6] and [5, §6], up to scalar normalization. Now $LR=(za,a^2)^\top$, again controlling both deviations, which proves (1). Dropping the last column for $z=0$ loses squared norm $|a|^2$. In the compression test of [5] the unnormalized trace power on the projected matrix is $2+\alpha |a|^2+O(|a|^4)$ while the required quantity is $2+2\alpha |a|^2+O(|a|^4)$. Dropping the last rows also discards the left copy. The theorem works on two such factors without either compression.

**Why the hypotheses still matter.** The split case permits arbitrary independent null blocks, including nonzero ones, whenever the given local minima exist. But even a flat spectrum need not give scalar compression. For example take the space spanned by $\operatorname{diag}(1,1,0)$ and $\operatorname{diag}(1,-1,1)$. Near the first input the tail contribution of a coefficient $z$ is of order $|z|^{2\alpha}$ and the spread penalty is $O(|z|^2)$, giving a local minimum by (2). The second generator has nonscalar top block. For such spaces the identities leading to (3) need not hold. This is a limit of the method, not a failure of local additivity.

Yang and Gour [1] cover invertible inputs and quadratic growth at arbitrary rank. Soga [2] gives a no-common-copy condition and a rectangular case. Cao [3] permits nontrivial varying supports under a one-sided condition on flat directions in one factor. Qian [4] gives amplification and reduction by closing zero-curvature directions. In our first example all orthogonal directions already have zero second variation. The full grid is absent, and in either compression of [5] an entire copy disappears. The new argument uses the **joint** rank residual and polarizes its small slices in the original factors. It does not infer local additivity from vanishing second variation.

## References

1. S. Yang and G. Gour, [The One Half Threshold for Local Additivity of Rényi Output Entropy](https://arxiv.org/abs/2612.06433), and X. Li's [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/15993).
2. Y. Soga, [#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156), [proof](https://github.com/gawakkyu0603-bit/physics/blob/9b2acce06e0d87a198e7844940326c17d9700cea/OpenRSI-Physics/physics-commons-pc91640/proof.md).
3. H. Cao, [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187), [proof](https://github.com/gitchw/physics-commons-contributions/blob/3e41f18ffa8320c6cca44838c3546a330c539938/pc91640/proof.md).
4. Q. Qian, [#16577](https://github.com/OpenRSI-Foundation/physics-commons/issues/16577), [proof](https://github.com/QingyunQian/OpenProblemHunter/blob/9302f3447bc3282fa37442e482ebb2e86a671db4/problems/quantum-information/PC-091640-renyi-local-core-reduction/submission/solution.md).
5. D. Titov, [#17800](https://github.com/OpenRSI-Foundation/physics-commons/issues/17800), [one fixed support and a compression test](https://github.com/DTitovAI/physics-commons-research/blob/78cf67887d7ea7eb2e4b1c98b52fe95a9079e887/pc-91640/proof.md).

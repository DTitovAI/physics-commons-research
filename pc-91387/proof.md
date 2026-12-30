# Sharp candidate-list PGM bounds for matrix-valued projection pencils

## 1. Result

This is a partial answer to [PC-91387](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91387). For prior-weighted signals $A_i=p_i\rho_i=V_i^*V_i$, stack the maps $V_i$ vertically. Their Gram matrix in label blocks is $G=(V_iV_j^*)_{ij}$. Zero rows within any block may be added or removed. Conversely, any nonzero positive semidefinite block matrix, after trace normalization and with nonzero diagonal blocks, gives such an ensemble by using block rows of its square root. We use homogeneity and omit overall normalization.

Take a finite label space $K=\bigoplus_{i=1}^N K_i$ with label projections $P_i$, an orthogonal projection $Q$ on $K$, and arbitrary positive semidefinite matrices $X,Y$ of the same finite size. Consider
$$
 G=Q\otimes X+(I-Q)\otimes Y.
\tag{1}
$$
Each label includes the whole second factor. We allow a change of orthonormal basis within each label.

**Theorem.** For $2\le k<N$, set $a=k/N$. For every ensemble (1) in either of the following classes,
$$
 e([N])\le(1+\sqrt{1-a})^2 B_k .
\tag{2}
$$

* **Ordered endpoints.** Either $X\preceq Y$ or $Y\preceq X$. There is no commutation assumption on $X,Y$, nor on the compressions of the labels to the range of $Q$.
* **Commuting compressed labels.** On the range of $Q$, the operators $Q P_i Q$ commute pairwise, or the analogous condition holds for $I-Q$. Here the endpoints need not be ordered or commute. In particular either projection may have rank one.

The theorem also holds for orthogonal sums of such examples inside the labels. The constant is best possible already for rank-one $Q$ with all label weights $1/N$, $X=0$ and scalar $Y=1$. A sharper matrix-dependent coefficient for the ordered case is given below.

For the nonzero-error equality cases in the ordered class orient the notation so $X\preceq Y$. Then (2) is an equality precisely when

1. $\sqrt X(\sqrt Y-\sqrt X)=0$, and
2. writing $Q=VV^*$ with $V$ isometric, the matrices $D_i=V^*P_iV$ decompose together into sectors on which they are either all $I/N$ or one is $I$ and the others zero. At least one uniform sector is present.

The proof uses the Gram representation in the literature on candidate lists [1,2] and the projection row method of [3]. In [3] the sharp result is for two Gram eigenvalues and the response is scalar. Here there can be arbitrarily many eigenvalues. We use a trace tested against a square-root difference to transfer the row method to ordered matrix endpoints. A second argument using the distance between square roots handles incomparable endpoints under the label assumption. The pair result in [4] assumes a common scale times projections for the individual signals. Our hypotheses do not impose this and the results do not subsume all of [4].

## 2. Error and a distance inequality

Write $\Delta$ for pinching to the diagonal label blocks, $\mathcal O=I-\Delta$ as a map, and $\|\cdot\|_2$ for the Hilbert-Schmidt norm. A subscript $S$ on a block matrix denotes principal compression. For the list $S$, put $T_S=V_S^*V_S$ where $V_S$ retains the rows of the list. By singular value decomposition, $V_ST_S^{-1/2}V_S^*=\sqrt{G_S}$ with the inverse on the support. The squared block norm in position $ji$ is $\operatorname{Tr} A_i T_S^{-1/2} A_j T_S^{-1/2}$, the corresponding unnormalized contribution. Thus, for a uniform $k$-subset and $p_2=k(k-1)/(N(N-1))$,
$$
 e(S)=\|\mathcal O\sqrt{G_S}\|_2^2,\quad
 B_k=p_2^{-1}\mathbb E e(S),\qquad
 e([N])=w\|H\|_2^2,\quad
 w=\|\mathcal O Q\|_2^2,\quad H=\sqrt Y-\sqrt X.
\tag{3}
$$
We may assume $w\|H\|_2^2>0$.

Write $A(t)=\sqrt{(1-t)Y+tX}$ for $0\le t\le1$. We need
$$
 \|A(t)-\sqrt X\|_2\le\sqrt{1-t}\,\|H\|_2,\qquad
 \|\sqrt Y-A(t)\|_2\ge (1-\sqrt{1-t})\|H\|_2 .
\tag{4}
$$
The second follows by the triangle inequality. For completeness, the squared distance of positive square roots is jointly convex. Indeed, in eigenbases for positive definite $U,V$, respectively, take entries of $J=U-V$. The squared distance is the sum of $|J_{ij}|^2/(\sqrt{u_i}+\sqrt{v_j})^2$. Using
$$
 (\sqrt u+\sqrt v)^{-2}=\int_0^1
 \frac{2\sqrt{b(1-b)}}{\pi(bu+(1-b)v)}\,db
$$
(by $b=\sin^2\theta$, followed by the tangent substitution), the sum is a positive weighted integral of
$$
 \sup_Z\{2\operatorname{Re}\operatorname{Tr} J^*Z
 -b\operatorname{Tr}Z^* U Z-(1-b)\operatorname{Tr}Z^*Z V\}.
$$
Each is a supremum of affine functions. Continuity extends the result to singular inputs. Apply it to $(Y,X)$ and $(X,X)$ to get (4). This also explains why simultaneous diagonalization of the endpoints is unnecessary.
## 3. Projection rows

We record the scalar part of the method in [3], including the equality condition we need. Write $p=(k-1)/(N-1)$. Let $\phi(x)=x f(x)$ on $[0,1]$ with $f$ continuous, nonnegative, nondecreasing and convex. Then
$$
 \mathbb E\operatorname{Tr}(\mathcal O Q_S)\phi(Q_S)
 \ \ge\ p_2 w f\big(p+(1-p)\bar d\big),\qquad
 \bar d=\frac{\sum_d d^2(1-d)}{w}\ge\frac1N .
\tag{5}
$$
In the sums $d$ runs over the eigenvalues of all $Q_{ii}$ with multiplicity. In fact $w=\sum d(1-d)$ by idempotence.

Choose the corresponding basis within each label. For a retained row with diagonal entry $d$ take the spectral probability measure of $Q_S$ at this row and write $x$ for the spectral variable. The mean is $d$ and the variance $v$ is the sum of the squared moduli of the off-block entries in that row. The row contribution on the left is $\operatorname{Cov}(x,\phi(x))$. For $d>0$ weight the measure by $x/d$ and denote the new expectation by $\mathbb E_*$. Then
$$
 \operatorname{Cov}(x,\phi(x))
 =d\operatorname{Cov}_*(x,f(x))+v\mathbb E_* f(x)
 \ge v f(d+v/d).
$$
The new covariance is nonnegative by monotonicity, and the new mean is $d+v/d$. A zero row contributes zero. Conditional on retaining this label, $\mathbb E v=p d(1-d)$. The function $v f(d+v/d)$ is convex on its interval because both factors are nonnegative, convex and nondecreasing. Apply Jensen first here, then across rows with weights $d(1-d)/w$.

For the final inequality in (5), the matrices $D_i$ defined in §1 sum to $I$ and have the nonzero spectra of $Q_{ii}$. Sum the squares of $D_j-(I-D_i)/(N-1)$ over $j\ne i$, test against $D_i$ and sum in $i$. This gives
$$
 \sum_d d^2(1-d)\ge\frac1{N-1}\sum_d d(1-d)^2.
$$
Equality forces $[D_j-(I-D_i)/(N-1)]\sqrt{D_i}=0$ for each $j\ne i$. If $D_i u=d u$ with $d>0$, every other $D_j$ acts on $u$ by $(1-d)/(N-1)$. For $d<1$ interchange $i,j$ to get $d=1/N$ since $N>2$. These eigenvectors span since $\sum D_i=I$. This is the decomposition stated in §1.

## 4. Ordered endpoints

Interchange $Q,I-Q$ and $X,Y$ if necessary so $X\preceq Y$. Define
$$
 \phi(x)=\operatorname{Tr} H(\sqrt Y-A(x)),\qquad f(x)=\phi(x)/x
$$
with the continuous extension at zero. Work on the support of $Y$, where $Y>0$. The series of $\phi$ at zero has nonnegative coefficients and no constant term. Indeed $H\succeq0$ by operator monotonicity of the square root. Set $R=(Y+rI)^{-1}$, $M=R^{1/2}(Y-X)R^{1/2}$. For $0\le x<1$,
$$
 \sqrt Y-A(x)=\frac1\pi\int_0^\infty
 r^{1/2} R^{1/2}\sum_{j\ge1}x^j M^j R^{1/2}\,dr .
$$
This follows by subtracting the scalar integral formulas for the square roots in functional calculus and expanding the resolvent. Here $0\preceq M\preceq I$. Monotone convergence after tracing with $H$ and continuity at one give the asserted properties of $f$ on the closed interval.

By spectral decomposition of $Q_S$, testing $-\mathcal O\sqrt{G_S}$ against $(\mathcal O Q_S)\otimes H$ now gives precisely the scalar trace on the left of (5). The constant term $I\otimes\sqrt Y$ drops out. By (3), Cauchy-Schwarz over matrices and lists, and $\mathbb E\|\mathcal O Q_S\|_2^2=p_2 w$,
$$
 p_2\sqrt{e([N]) B_k}
 \ \ge\ p_2 w f\big(p+(1-p)\bar d\big)\ge p_2 w\,\phi(a)/a .
\tag{6}
$$
Here $p+(1-p)/N=a$. Using (4),
$$
 \phi(a)=\|H\|_2^2-\operatorname{Tr}H(A(a)-\sqrt X)
 \ge (1-\sqrt{1-a})\|H\|_2^2 .
$$
Consequently (2) holds, with the refined coefficient
$$
 \left[\frac{\|H\|_2^2}{f(p+(1-p)\bar d)}\right]^2
 \le\left[\frac{a\|H\|_2^2}{\phi(a)}\right]^2\le(1+\sqrt{1-a})^2 .
$$

For equality at the last bound, Cauchy-Schwarz and (4) require $A(a)=\sqrt X+\sqrt{1-a}\,H$. Squaring gives $\sqrt X H+H\sqrt X=0$, hence $\sqrt X H=0$ in an eigenbasis of $\sqrt X$. This splits off the common part and gives $f(x)=\|H\|_2^2/(1+\sqrt{1-x})$, strictly increasing. Thus (6) forces $\bar d=1/N$ and §3 applies. Conversely, on each uniform sector local isometries turn $Q$ into copies of the all-ones matrix divided by $N$. Each list compresses a copy to a matrix with one nonzero eigenvalue $a$. The common internal part and the label-exclusive sectors contribute no errors, and on the other part the off-block root scales on restriction by $1/(1+\sqrt{1-a})$. This verifies sufficiency.
## 5. Incomparable endpoints with commuting label effects

Orient so $D_i=V^* P_i V$ commute. Diagonalize them simultaneously. For each joint basis vector $u$, the vectors $P_i V u$ have squared lengths $b_i\ge0$ summing to one. Within each label the images for distinct joint basis vectors are orthogonal since the $D_i$ are diagonal. Thus after label-preserving isometries, (1) splits as an orthogonal sum of rank-one projection pencils and unused directions carrying only $Y$. Errors add. It suffices to take $Q=vv^*$ with label weights $b_i$.

For a list put $t=\sum_{i\in S} b_i$ and $w_S=\sum_{i\ne j\in S}b_i b_j$. If $t>0$, $Q_S/t$ is a projection. Taking the square root separately on its range and complement gives
$$
 e(S)= w_S\frac{\|\sqrt Y-A(t)\|_2^2}{t^2}
 \ge w_S\|H\|_2^2 (1+\sqrt{1-t})^{-2}
$$
by (4). The zero case contributes zero. The scalar factor is increasing and convex. To average with weights $w_S$, first choose an ordered pair with probability proportional to $b_i b_j$ for $i\ne j$, then include it and fill the list uniformly from the others. The expected weight of the two selected labels combined equals $2\sum b_i^2(1-b_i)/w\ge2/N$ by (5) for the rank-one projection. The expected retained weight is therefore at least
$$
 2/N+\frac{k-2}{N-2}(1-2/N)=a.
$$
Use Jensen and $\mathbb E w_S=p_2w$ to conclude. For positive error, equality requires uniform weights by strict increase and §3, then equality in the triangle and first bound in (4). This again forces $\sqrt X H=0$ in this orientation.

## 6. Examples and the remaining question

For instance take three one-dimensional labels, $Q=vv^*$, $|v_i|^2=(1/2,1/3,1/6)$, and
$$
 Y=\begin{pmatrix}4&0\\0&2\end{pmatrix},\qquad
 X=\begin{pmatrix}2&1/2\\1/2&1\end{pmatrix}.
$$
Then $0<X<Y$, $XY\ne YX$, and $G$ has four distinct eigenvalues. Each signal has two unequal positive eigenvalues, given up to normalization by its diagonal Gram block. The priors differ. Replacing the upper left entry of $X$ by $5$ makes the endpoints incomparable, still covered by §5. To get many distinct eigenvalues one may take $Y$ diagonal positive with distinct entries and $X$ a small positive noncommuting perturbation of $Y/2$ for §4.

The restriction to a common projection in (1) is substantive. A general Gram matrix need not have any such factorization in label coordinates. Even in (1), incomparable endpoints with noncommuting label effects are not covered in general. In that case the positive-power argument for $\phi$ is unavailable, and the reduction to rank-one sectors can fail. A direct proof using the full compressed spectral pair distribution, or a different global comparison for arbitrary Gram matrices, remains open here.

## References

1. K.-Y. Lee and L. Lami, [Sharp pairwise reduction for quantum hypothesis testing](https://arxiv.org/abs/2609.28440), for the related pair problem and simplex example.
2. R. B. Rødgaard, [Strict monotonicity of universal candidate-list constants for quantum state discrimination](https://raw.githubusercontent.com/FSD-roedgaard/fsd-research/eae163b3d3db884fabc7e0426cba7885360cd984/papers/candidate-list-discrimination/main.tex), for the general setting and variational integral.
3. [Submission 14616](https://github.com/OpenRSI-Foundation/physics-commons/issues/14616), [proof §2](https://github.com/gitchw/physics-commons-contributions/blob/556d2db9de71d59dc951640127f6deb8333d5e3b/pc91387/proof.md), for the scalar projection argument and row inequality.
4. [Submission 15466](https://github.com/OpenRSI-Foundation/physics-commons/issues/15466), [materials](https://github.com/JRMark-Lab/openphysics/tree/da310a7c6fc6f444aa7b2b5a0a4073ae6592617b/PC-91387), for the separate pairwise flat-signal theorem.

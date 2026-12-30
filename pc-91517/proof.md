# The mode factor in adaptive Gaussian tomography

## 1. Statement and approach

**Theorem (PC-91517).** Write $B=\log\log E$ with natural logarithms. For each fixed $0<\epsilon<1/2$, along every sequence specified in [the problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91517), eventually
$$
N_\epsilon(n,E)\ \ge\ nB/100 .
$$
This is a worst-case copy lower bound. It allows joint Gaussian measurements on arbitrarily sized fresh batches, classical feedback including the batch sizes, randomization and arbitrary classical estimates. It already holds on centered pure inputs. No transposed copies or quantum memory between batches are used in the model.

Chen, Gong, Ye and Zhang [1, §3, p. 15] ask whether the mode factor in the energy term is necessary. Their adaptive Fisher information argument gives a single-mode lower bound. Here an information recursion runs once per **block of order $n$ copies** in the sense of amortized cost, even with many adaptive rounds in a block. The fixed-error upper bound reported in [1] from [2] is $O(n^3+(n+\log B)B)$. It is $O(nB)$ under the hypotheses $B/n^2\to\infty$ and $\log B=o(n)$ of this question. We do not claim sharp constants or the optimal complexity for all regimes.

The hard parameter is a symmetric matrix. Every direction $vv^T$ has a one-dimensional precision integral. For a short run of earlier batches, expose the latent position variables of all but one of them in the analysis. There are then directions invisible to all exposed batches. Varying which batch is left unexposed gives enough such directions to control the whole precision. An inverse moment estimate permits averaging even when the random directions are nearly dependent. Simply treating every batch separately in the information recursion would lose the factor $n$.

## 2. Prior and accuracy

Use twice the physical covariance, in position-then-momentum order. Put $\lambda=E/n^4$ and let $A$ be standard normal in the real symmetric matrices with the Frobenius inner product, so its $s=n(n+1)/2$ orthonormal coordinates are independent $N(0,1)$. Consider the normalized wave function
$$
\psi_A(q)=(\pi\lambda)^{-n/4}
   \exp(-\|q\|^2/(2\lambda)+i q^T A q/2).
$$
Applying $-i\nabla$ gives double covariance and energy
$$
V_A=\begin{pmatrix}\lambda I&\lambda A\\
 \lambda A&\lambda A^2+\lambda^{-1}I\end{pmatrix},\qquad
\langle H\rangle_A=\tfrac14[\lambda(n+\|A\|_F^2)+n/\lambda].
$$
The prior probability of violating the energy bound is $o(1)$ by Markov's inequality since $\mathbb E\|A\|_F^2=s$. Keep the full prior. A protocol with budget $N$ may be stopped at the budget and completed arbitrarily on undefined histories. Zero-copy operations can be absorbed into classical randomness. Its prior success must be at least $(2/3)(1-o(1))$.

The Gaussian integral, diagonalizing $A-A'$, gives
$$
|\langle\psi_A,\psi_{A'}\rangle|^2
=\det(I+\lambda^2(A-A')^2/4)^{-1/2}.
$$
If one output is accurate for both inputs, their mutual trace distance is at most $2\epsilon$. For pure states this distance is the square root of one minus the squared overlap. Expanding the product in the determinant and retaining the constant and linear terms shows that the successful set at any one output has Frobenius diameter at most
$$
a_\epsilon/\lambda,\qquad a_\epsilon=2\sqrt{(1-4\epsilon^2)^{-2}-1}.
$$

For a transcript $T$ including the protocol coins, use the joint score with respect to $A$ of prior density times transcript likelihood. Denote the expected squared norm by $F(T)$ and the expected square in a unit direction $H$ by $F_H(T)$. Initially $F=s$. The increment of either quantity is the expected conditional Fisher information of the next observation, by conditional mean zero of its score. All choices at fixed past and coins are parameter-independent. Record raw Gaussian outcomes, allowing any desired processing in the protocol.

Here is the elementary density bound used throughout. Fix a direction and use $A=A_0+tH$ with $A_0\perp H$. With $g(t,z)$ the joint density, $z$ collecting all other coordinates and recorded data against a reference independent of $t$,
$$
\int \sup_t g(t,z)\,dz
\le\iint|\partial_t g(t,z)|\,dt\,dz
\le\sqrt{F_H}.
\tag{1}
$$
The first inequality follows from absolute continuity on compact intervals and integrability on the line, the second from Cauchy-Schwarz. References may include probability kernels for the recorded data. For Gaussian observations one can use a standard Gaussian on their nondeterministic coordinates at each fixed history. The support is parameter-independent because the input covariance is positive definite. This gives smooth likelihoods in $t$ at fixed histories, regardless of discontinuous feedback. The finite information bounds below also justify integrability of the derivative. If some kernels are independent of $t$, one can use those very kernels as reference even when singular.

Apply (1) to any fixed unit direction at the final transcript. At each fixed $z$ the successful set in $t$ has length at most $a_\epsilon/\lambda$. Thus
$$
(2/3)(1-o(1))\le (a_\epsilon/\lambda)\sqrt{F(T_{\rm final})}.
\tag{2}
$$
No assumption on bias, purity of the output, or reconstruction of every coordinate is needed.
## 3. A batch estimate uniform in the measurement

For $k$ copies set $d=kn$, $M=I_k\otimes A$, $\Omega=\left(\begin{smallmatrix}0&I_d\\-I_d&0\end{smallmatrix}\right)$. The covariance in §2 becomes $V_M$ with the enlarged identity. After scaling outcomes by $\sqrt{2}$ and removing known offsets, the Gaussian seed model of [1, §4] has outcome covariance $V_M+W$, $W+i\Omega\succeq0$. Allow more generally
$$
Y=L Z+\xi,\qquad Z\sim N(0,V_M),\quad \xi\sim N(0,R)
\quad\text{independent},\qquad R+iL\Omega L^T\succeq0 .
$$
Here $L=(L_q,L_p)$ is real. This also covers measured commuting quadratures without noise, including ideal homodyne. The auxiliary $Z$ is a classical representation of this particular outcome law. The measuring device has access only to $Y$. Drop deterministic rows by restricting to the common support, and write
$$
\Sigma=L V_M L^T+R,\qquad K=L_p^T\Sigma^{-1}L_p.
$$
Put $G=\sqrt{\lambda}(L_q+L_pM)$. Since $\Sigma=GG^T+\lambda^{-1}L_p L_p^T+R$, we have $0\preceq K\preceq\lambda I$. For symmetric $H$ put $J=I_k\otimes H$. The directional Fisher information is
$$
\mathcal I[H]=\tfrac12\|\Sigma^{-1/2}\dot\Sigma\Sigma^{-1/2}\|_F^2
\le 2\lambda\operatorname{tr}(J^2K).
\tag{3}
$$
Indeed $\dot G=\sqrt\lambda L_p J$, $\dot\Sigma=\dot G G^T+G\dot G^T$, and $\|\Sigma^{-1/2}G\|_{\rm op}\le1$. The sum of the squares of a symmetric orthonormal basis is $(n+1)I/2$ by using the diagonal and normalized off-diagonal pairs. Thus the trace information of the batch is at most $(n+1)\lambda\operatorname{tr}K$.

**Line integral.** For any fixed measurement and unit real $v$, put $P_v=I_k\otimes vv^T$. Then
$$
\int_{\mathbb R}\operatorname{tr}(P_v K(A+t vv^T))\,dt\le\pi k.
\tag{4}
$$

First let $L=I$, $R=W$. By Williamson's decomposition a physical $W$ dominates a pure covariance (replace its symplectic eigenvalues by one), increasing the precision when we make this replacement. A pure covariance has the form
$$
\begin{pmatrix}U&UC\\ CU&U^{-1}+CUC\end{pmatrix},
\qquad U>0,\quad C=C^T,
$$
as follows from $W\Omega W=\Omega$. Take $D=\lambda^{-1}I+U^{-1}$. The lower diagonal block of $(V_M+W)^{-1}$ is
$$
[D+(M-C)D^{-1}(M-C)]^{-1}=\operatorname{Im}(M-C-iD)^{-1}.
$$
The first identity is the Schur complement with $D^{-1}=\lambda U(\lambda I+U)^{-1}$. The second follows by factoring $D^{1/2}$ on both sides and diagonalizing the resulting real symmetric middle matrix.

Split along the range of $P_v$ and its orthogonal complement. The compression of $(M-C-iD+tP_v)^{-1}$ to the range is $(T+tI_k)^{-1}$ where $T$ is the Schur complement of the complementary block. That block is invertible by strict negativity of the imaginary part. Also $\operatorname{Im}T\prec0$, by lifting a range vector with a complementary component that zeros the complementary output. If the complementary space is empty, take the original matrix for $T$. All eigenvalues of $T$ have strictly negative imaginary parts. The imaginary part of the trace of the resolvent is a sum of $k$ Cauchy kernels, counting algebraic multiplicity, each with integral $\pi$. This proves (4) without a simultaneous eigenbasis or independence across the $k$ copies of the measurement noise.

For the general readout, stack $I_{2d}$ below $L$ to give $\widetilde L$ and take $\widetilde R=\operatorname{diag}(R+\delta I,rI)$ for $\delta>0$. A large enough $r$ makes $\widetilde R+i\widetilde L\Omega\widetilde L^T$ positive by the Schur complement. The effective seed
$W=(\widetilde L^T\widetilde R^{-1}\widetilde L)^{-1}$ is physical by congruence with the left inverse $W\widetilde L^T\widetilde R^{-1}$. By matrix inversion and the information inequality for dropping rows (or a Schur complement),
$$
(V_M+W)^{-1}=\widetilde L^T(\widetilde L V_M\widetilde L^T+\widetilde R)^{-1}\widetilde L
\succeq L^T(\Sigma+\delta I)^{-1}L .
$$
Use the momentum block and Fatou's lemma as $\delta\downarrow0$ to finish (4).

In particular, for a fixed size $k$ but arbitrary choice of measurement from a previous transcript $T$, (1) and (4) give
$$
\mathbb E\operatorname{tr}(P_v K)\le\pi k\sqrt{F_{vv^T}(T)}.
\tag{5}
$$
In the integral at fixed $z$ the previous transcript and the choice of measurement stay fixed. This applies as well when an auxiliary variable independent of the initial parameter is fixed and $v$ is chosen as a function of that variable, with the information computed in the resulting experiment.
## 4. A short prefix costs only a fractional power

Start with any past transcript $T$ of information $F=F(T)$. For now fix a list of positive sizes $k_1,\ldots,k_\ell$ with $m=\sum k_i\le b=\lfloor n/4\rfloor$, followed by a target batch of size $k\le N$. The list is deterministic, the measurements are fully adaptive. We bound the expected information of the target alone in terms of $F$, uniformly in this list and the policies. Denote its precision by $K_*$.

For the prefix of $m$ fresh copies use independent standard normal columns $x_j,w_j\in\mathbb R^n$. Realize the two parts of each $Z_j$ as
$$
\sqrt\lambda\, x_j,\qquad
\sqrt\lambda\, A x_j+\lambda^{-1/2}w_j .
$$
Stack the $x_j$ as columns of $X$, grouped by prefix batch. At the start these are independent of $(A,T)$. All noises can be generated from independent fresh randomness given the measurement choice.

Fix $i$ and expose **only to the analyst** $X_{-i}$, the columns outside prefix batch $i$. Choose any unit $v$ in $U_i=\ker X_{-i}^T$, measurably from $X_{-i}$ alone. Hold these columns fixed. Along a line in direction $vv^T$:

* Each prefix batch other than $i$ has a conditional kernel independent of the line coordinate at each fixed history, since $vv^T x_j=0$ for its exposed positions. This remains true after $i$, even though the realized histories may now depend strongly on the line coordinate.
* The directional information immediately before $i$ is therefore its initial value, at most $F$. Batch $i$ is still a full Gaussian observation with its own positions integrated out. Equations (3) and (5) bound its expected directional increment by $2\pi\lambda k_i\sqrt F$.
* The target measurement still uses only the actual history. Its positions have not been exposed. Apply (5) to that choice with the directional information just bounded.

In particular, with $Q_i$ the orthogonal projection onto $U_i$, summing over an orthonormal basis of $U_i$ gives
$$
\mathbb E\big[\operatorname{tr}((I_k\otimes Q_i) K_*)\mid X_{-i}\big]
\le \pi n k \sqrt{F+2\pi\lambda m\sqrt F}.
\tag{6}
$$
For clarity, in this conditional calculation disintegrate the prior into the coordinate on $vv^T$ and its orthogonal nuisance coordinates, keeping their joint density. Use the kernels of exposed batches themselves as reference kernels at fixed nuisance coordinates. Their possibly singular laws have likelihood ratio one along the line. The only line scores are those of the original joint experiment through $T$ and batch $i$. The cross term vanishes by conditional mean zero. No derivative of the rule choosing $v$ or of the feedback is taken. In particular we have not conditioned on any **outcomes** to justify independence of the columns.

We must convert (6) into a bound on the full trace even though different $i$ use different exposures. All the traces on the left are random variables on the same original space of latent columns and measurements. Suppose $m>0$. Almost surely $X$ has full column rank. Define
$$
C_X=\|X\|_F^2\operatorname{tr}((X^T X)^{-1}),\quad
L_*=\sum_i\operatorname{tr}((I_k\otimes Q_i)K_*).
$$
Then $I\preceq C_X\sum_i Q_i$. In fact, write $y=Xh+y_\perp$ with $y_\perp\perp\operatorname{ran}X$. The squared distance of $y$ from the span of $X_{-i}$ is at least
$\|y_\perp\|^2+\sigma_{\min}(X)^2\|h_i\|^2$, by minimizing over the coefficients outside block $i$. Sum over $i$ and use $\|Xh\|^2\le\|X\|_F^2\|h\|^2$.

For all sufficiently large $n$,
$$
\mathbb E C_X\le
\frac{m\sqrt{nm(nm+2)}}{\sqrt{(n-m-1)(n-m-3)}}\le 4n^2.
$$
Indeed each diagonal entry of $(X^T X)^{-1}$ is the reciprocal of the squared distance of one column from the span of the others. The squared distance has chi-square law with $n-m+1$ degrees of freedom. Use its inverse second moment, obtained by integrating the gamma density, and Cauchy-Schwarz with $\|X\|_F^2$. There is no selection on the realized schedule in this calculation.

We have $\operatorname{tr}K_*\le C_X L_*$ and also $\operatorname{tr}K_*\le kn\lambda$. Interpolating pointwise and then using Cauchy-Schwarz gives
$$
\mathbb E\operatorname{tr}K_*\le
\sqrt{kn\lambda\,(\mathbb E C_X)(\mathbb E L_*)},
\qquad
\mathbb E L_*\le \pi m n k \sqrt{F+2\pi\lambda m\sqrt F}.
\tag{7}
$$
No independence between the precision and the frame bound is needed. Discarding a small exceptional probability for $X$ could be fatal at the energies here.

Write $f=F/\lambda^2$. When $f\le1$ the radical on the right of (7) is at most $\lambda\sqrt{1+2\pi m}\,f^{1/4}$. For $m=0$, sum (5) over a fixed basis to get $\pi n k\sqrt F$ directly for the trace bound. In either case, using (3), for sufficiently large $n$ the expected target **trace information increment** is at most
$$
100 (n+1)^5 k\,\lambda^2 f^{1/8}.
\tag{8}
$$
This estimate permits even a very large target. Only the prefix must be short.
## 5. Arbitrary adaptive sizes and the lower bound

Pack consecutive whole batches greedily into blocks of at most $b$ copies. A batch larger than $b$ is a singleton block. Whether the next batch fits is known before taking it. Include all randomness in the initial independent coins, so the next instruction requires no new parameter-dependent observation. Consecutive nonempty blocks have combined size greater than $b$, hence there are at most $2N/b+1\le16N/n+1$ blocks for large $n$. Pad by empty blocks to a deterministic count $r=\lfloor16N/n\rfloor+1$. No joint measurement is split.

At a fixed block start take the actual unconditional law of $(A,T)$ there. List all possible nonempty ordered size lists **through a target** in this block. They are compositions of totals at most $b$ or a single large size at most $N$, at most $2^b+N$ lists. For each, run an auxiliary experiment from this same start committing to those sizes. When the protocol asks for the listed size and is still in the block, perform exactly its requested measurement. At the first mismatch and thereafter use arbitrary fixed valid measurements of the prescribed sizes. The auxiliary experiment can use extra copies off the matching paths. Its sizes are deterministic, as required by §4.

For each list, the event of matching through the target is determined before the target outcome. Its probability law up to that point agrees on matching paths in the two experiments, by sequential construction. The actual expected contribution from these paths is bounded by the unconditional auxiliary target contribution by nonnegativity. Summing counts each actual batch once, as the last entry of its realized prefix. This argument neither conditions the prior on a schedule nor replaces a large measurement by separate smaller measurements.

Let $f_j$ be the normalized joint information through block $j$. The score increments are orthogonal including at the block boundaries, by padding to a finite number of observations with zero increments and using past-measurable decisions. From (8), whenever $f_j\le1$,
$$
 f_{j+1}\le D f_j^{1/8},\qquad
 D=1+100(n+1)^5 (N+1)(2^b+N),\qquad f_0=s/\lambda^2 .
$$
If $N<nB/100$, then $\log D=O(n+\log(1+B))$ and $r\le0.16B+1$. Up to and including a first crossing of one,
$$
\log f_j\le 8^{-j}\log f_0+\tfrac87\log D
\le 8^{-r}\log f_0+\tfrac87\log D.
$$
Here $\log f_0=-2e^B+O(\log n)$ and $1-0.16\log8>0$. Since $n^2=o(B)$ and $\log B=o(n)$, the right side tends to $-\infty$. Thus there is no crossing, and $f_r=o(1)$ contradicts (2). This proves the claim.

## 6. Scope and checks

The bottleneck is the number of input modes per block, not the dimension of the output readout. The rank-one shift in (4) has the same sign on all copies. Position columns can be exposed afresh at a block start because the model passes only classical data. These are specific uses of the measurement restrictions. The argument does not bound protocols given conjugated copies, arbitrary non-Gaussian readouts or coherent quantum memory between rounds.

The accompanying deterministic checks test covariance identities, line areas, direction coverage and packing. The proof of the asymptotic statement is analytic.

1. S. Chen, W. Gong, Q. Ye, Z. Zhang, [The log log jam in Gaussian state tomography](https://arxiv.org/abs/2607.12983v1), especially §§3–4 and the adaptive information approach.
2. L. Bittel, F. A. Mele, J. Eisert, A. A. Mele, [Energy-independent tomography of Gaussian states](https://arxiv.org/abs/2508.14979), for upper-bound context.
3. B.-S. Pan, Z. Zhang, S. Chen, J. Preskill, [Heterodyne Is All You Need](https://arxiv.org/abs/2612.18669), for the distinct non-adaptive setting.

# Prescribed complex spacings with opposite local mixing in isospectral spin chains

Denis Titov · Independent researcher · [PC-5710](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5710)

## 1. Question, convention and results

We study uniform decay of the specified connected local correlations, meaning $\sup_n |C_n(t)|\to0$ as $t\to\infty$. For finite chains with individual decay this is also equivalent to vanishing along every sequence $t,n\to\infty$. Use physical eigenvalues before unfolding, with the generator acting on states. The complex spacing ratios of [Sá, Ribeiro and Prosen](https://arxiv.org/abs/1910.12784) use the complex displacements to the nearest two neighbors of an eigenvalue. They are unchanged by a common translation and positive rescaling.

**Theorem 1.** Prescribe for each large $n$ **any** list of $n$ distinct complex numbers in $|z+1|\le1/4$. There are bounded finite-range spin-chain Lindbladians, each in a strong one-excitation sector with a unique stationary state, and the same fixed local Hermitian probe with the following properties.

* The whole charge $+1$ block of the physical generator under an additional covariance has exactly the prescribed spectrum at zero detuning and extra dephasing. This block alone propagates the stationary correlation. Every eigenvalue in it has nonzero observable residue in both examples. Its decay rates are at least $3/4$.
* Varying one local rotation leaves **all** Liouvillian spectra unchanged, also block by block. At one endpoint the autocorrelation decays uniformly in length. At the other it remains of order one at times growing at least as a constant times $n^{1/19}$. No zero spacing or Jordan block in the measured sector is required.
* There is an explicit crossover under changes in the rotation, drive and dephasing. The proof gives the signal profile and a large lower bound on absolute residue sums.

In particular start with eigenvalues $z_j$ of a standard complex Ginibre matrix, and take
$-1+z_j/[4(1+\max_l|z_l|)]$.
The spectrum is simple almost surely (the discriminant vanishes on a polynomial null set). The **entire finite-size collection of ratios** in the measured block is exactly the Ginibre one, realization by realization. No asymptotic spacing approximation is used. Both chains can use the same draw. The same conclusion on opposite diagnoses holds with independent continuous points in the disk, or with a deterministic list. This is an existence construction, not a claim of Ginibre eigenvectors, of chaotic microscopic dynamics, or of Ginibre statistics in the other blocks.

[Theorem 2](sampling.md) gives an exact general test from weighted spectral pairs, with a sharp condition on the sampling widths. We also give sufficient conditions transferring ensemble information into decay. These are separate from Theorem 1. The conclusions concern local observables, not global trace-norm mixing.

In [our earlier result #2572](https://github.com/OpenRSI-Foundation/physics-commons/issues/2572) the copying example had a triangular population sector with special spectra. Here the point configuration in the entire probed charge block is freely prescribable. Our construction uses fine tuning, size-dependent coefficients and a low-density sector. It does not analyze typical finite-density chaotic chains. [Comparisons and limitations](review.md).

## 2. A banded matrix with a local long-lived direction

Let $S e_j=e_{j-1}$ on $m$ coordinates, $S e_1=0$, where $m\ge2$. Let
$$
 u=m^{-1/2}\sum_j e_j,\qquad v=(e_1-u/\sqrt m)/\sqrt{1-1/m}.
$$
Use $u$ as the first basis vector, followed by orthogonal contrasts obtained by removing one endpoint at a time from the current interval, alternately left and right, starting on the left. Each contrast is the removed unit coordinate projected perpendicular to the constant vector on that interval and normalized. In particular the second vector is $v$. The span after $j$ removals is exactly the space of vectors constant on the remaining interval. Both $S$ and $S^*$ send this space into the one after at most two more removals, since the two endpoints are then gone. Thus the matrix $J$ of $S$ has half-bandwidth at most two.

For $1\le k<m$ direct summation gives
$$
 u^*S^k u=1-k/m,\quad v^*S^k v=-k/[m(m-1)],\quad
 u^*S^k v+v^*S^k u=(2k/m-1)/\sqrt{m-1}.
 \tag{1}
$$
For $k=0$ the first two entries are one and the last is zero. For $k\ge m$ all vanish. A Poisson average of these entries will yield the time profile. We next split all the poles while preserving locality.

### 2.1 A quantitative inverse for the diagonal

Write $D(d)=\operatorname{diag}d$ and define on complex vectors
$$
 F_k(d)=\frac1{k+1}\operatorname{tr}(J+D(d))^{k+1},\qquad 0\le k<m.
$$
We claim that every list of roots $\xi_i$ with $|\xi_i|\le b_m=1/(4096m^9)$ is the spectrum of $J+D(d)$ for some $\|d\|_\infty\le r_m=1/(128m^5)$ with invertible derivative of $F$.

Indeed $F(0)=0$, and $A=F'(0)$ has entries $A_{ki}=(J^k)_{ii}$. For a polynomial $P(z)=\sum_{k<m}a_k z^k$ put $y=A^\top a$. Then $a_0$ is the mean of $y$. In the original coordinates take the trace of $P(S)$ compressed to the space constant on the interval of length $l$. Its other $m-l$ basis vectors can be the removed coordinate vectors. Equating the two traces gives
$$
 B_l=l\left(\sum_{i=1}^{m-l+1}y_i-(m-l)a_0\right)
 =\sum_{k<l}(l-k)a_k,\qquad B_0=0 .
$$
Thus $a_k=B_{k+1}-2B_k+B_{k-1}$ for $1\le k<m$. Since $|B_l|\le2m^2\|y\|_\infty$, the transpose inverse has maximum row sum at most $8m^2$, so $\|A^{-1}\|_\infty\le8m^3$ in the induced norm.

On the ball of radius $r_m$, telescoping the powers in $F'(d)$ bounds $\|F'(d)-A\|_\infty$ by $2m^2 r_m$. Each entry costs at most $k r_m(1+r_m)^{k-1}$. For $q_k=\sum_i \xi_i^{k+1}/(k+1)$, $\|A^{-1}q\|_\infty\le8m^4 b_m$. Hence $d\mapsto A^{-1}(q-F(d)+Ad)$ maps the ball into itself with Lipschitz constant at most $1/8$. Its fixed point has invertible derivative of $F$ there in the sense that $F'(d)$ is invertible by the same perturbation bound. The first $m$ power sums fix the characteristic polynomial by Newton's identities.

### 2.2 Distinct poles and nonzero residues

For a simple $\xi_i$ the scalar resolvent residue at either of the first two coordinates equals
$$
 \frac{[\operatorname{adj}(\xi_i I-J-D(d))]_{jj}}
 {\prod_{l\ne i}(\xi_i-\xi_l)},\qquad j=1,2.
$$
At zero shift and zero perturbation the numerator is the diagonal entry of $J^{m-1}$, respectively $1/m,-1/m$ by (1). Its change is at most
$(m-1)(r_m+b_m)(1+r_m+b_m)^{m-2}<1/(2m)$
by telescoping the exterior power of order $m-1$ on the corresponding minor. Both absolute residues therefore exceed $(2b_m)^{1-m}/(2m)$.

## 3. Installing an arbitrary point configuration

For all sufficiently large $n$ take the largest $m\ge2$ with
$$
 n\ge m(8192m^9)^2 .
$$
Thus $m\asymp n^{1/19}$. Divide the circumscribing square of the disk into $8192m^9$ parts per side. Some cell contains at least $m$ points. Choose $m$ of them, take one as $\lambda_0=-g+i\omega$ and put $\xi_i=(\lambda_i-\lambda_0)/g$. Here $3/4\le g\le5/4$, and the cell diagonal divided by $g$ is less than $b_m$. Use as core
$$
 K_c=\lambda_0 I+g(J+D(d)).
$$
It has exactly these eigenvalues. The ideal core $K_*=\lambda_0 I+gJ$ has negative Hermitian part bounded away from zero at scale $m^{-2}$ since
$1-\cos(\pi/(m+1))\ge 1/(2m^2)$,
using the sine eigenbasis of $(S+S^*)/2$. In particular $-\operatorname{Re} K_c\succeq g I/(3m^2)$, where matrix real part denotes Hermitian part. Duhamel's formula gives
$$
 \sup_{t\ge0}\|\exp(tK_c)-\exp(tK_*)\|\le 3m^2 r_m .
$$
The small perturbation is in operator norm, not an assumption about stable eigenvectors.

For the remaining poles use a complex symmetric tridiagonal tail $K_t$ with tiny nonzero off-diagonals. At zero bonds take the prescribed tail poles on the diagonal. The derivative of the power sums divided by their orders with respect to the diagonal is a Vandermonde matrix, invertible since the poles are distinct. By the inverse function theorem one can readjust the diagonal for sufficiently small bonds with exactly unchanged poles and $-\operatorname{Re} K_t\succeq I/2$. The first coordinate has nonzero residue at every pole. Indeed a right eigenvector cannot vanish there by the tridiagonal recurrence. Its transpose is a left eigenvector by complex symmetry, with nonzero pairing by simplicity.

Interlace the core and tail in physical order, first core coordinate, first tail coordinate, second core coordinate, second tail coordinate, and so on until one runs out. The half-bandwidth is at most four. For now use $K_c\oplus K_t$ in that order. Write $f$ for the first tail coordinate and use the probe direction
$$
 p_\theta=(f+\cos\theta\, v+\sin\theta\, u)/\sqrt2.
$$
Here $u,v$ denote the first two core coordinates in the contrast basis. The endpoint probes $\theta=0,\pi/2$ each see every pole, with half the single-block residues.

One can and will connect the two blocks by a sufficiently small nonzero complex symmetric bond between their first sites. Readjust the diagonal to preserve the exact prescribed poles. Indeed the separate moment maps have nonsingular diagonal derivatives, also at the chosen small tail bonds. Affine rescaling of the core gives an invertible triangular change of power sums. The map multiplying the two monic characteristic polynomials has invertible derivative for relatively prime polynomials. If $\dot P Q+P\dot Q=0$, coprimality and the degree bounds force both variations to vanish. Newton's identities now give the joint assertion. Apply the inverse function theorem again. For each finite $n$ choose the bond sufficiently small that
* both endpoint residues remain nonzero and the core residues have magnitude at least $(2b_m)^{1-m}/(8m)$,
* the perturbed matrix $K$ differs from the direct sum in operator norm by at most $m^{-6}/100$.

These are open conditions at the direct sum with the stated slack. There is no uniform lower bound on the added bonds. In particular $-\operatorname{Re}K\succeq I/(8m^2)$ and the semigroups of $K$ and of the direct sum differ uniformly by $O(m^{-4})$, again by Duhamel. All operator norms of generators on this block are bounded independently of size. For the finite initial sizes one may simply use a dissipative tridiagonal tail for the full list, with the same local probe for both and no rotation. These sizes have individual exponential decay.

[Sections 4–5 · Local implementation and crossover](chain.md) · [Theorem 2 · General criterion](sampling.md)

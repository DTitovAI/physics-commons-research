# Removing a dark output in mixed Gaussian metrology

Denis Titov (DTitovAI) · PC-91212

## 1. Results

Use the conventions of [PC-91212](https://openrsi.foundation/openrsi-physics/commons/p/PC-091212/). Fix $\nu>1$, real symmetric $H\ne0$ of size two and total mean derivative $u\in\mathbb R^2$. With $J=\left(\begin{smallmatrix}0&1\\-1&0\end{smallmatrix}\right)$, $\Omega=I_m\otimes J$, $H_m=I_m\otimes H$, put
$$
 G_m(u)=\sup\left\{2u^T K_{11} u+\tfrac12\operatorname{tr}[(K H_m)^2]\right\},
 \qquad K=(\nu I+M)^{-1},\quad M>0,\quad M+i\Omega\succeq0 .
$$
Here output 1 is bright, the remaining outputs dark. Write $C=G_1(0)$. A real orthogonal mixer gives $F_m(\nu,v,H)=G_m(\sqrt m\,v)$ as in the problem and [N]. In comparing different dimensions below we **keep $u$ fixed**. One can append an optimal dark output, so $G_m\ge G_{m-1}+C$.

**Theorem.**

1. For every even $m\ge2$, $G_m(u)=G_{m-1}(u)+C$, with no restriction on the noise or direction.
2. For $1<\nu\le2$ and every $m\ge1$,
$$
                      G_m(u)=(m-1)C+G_1(u).
$$
3. Whenever homodyne attains $C$, $G_m(u)=G_3(u)+(m-3)C$ for every $m\ge3$. In particular this reduction holds for $\nu\le1+\sqrt2$. When the covariance-only optimizer is a unique homodyne precision, any strict increase $G_m>G_{m-1}+C$ requires $m=3$ and exactly two homodyne squeezing parameters in every compact pure optimizer.
4. When the covariance-only optimizer is unique and nonsingular, a strict increase requires odd $m\ge3$ and precisely $(m-1)/2$ or $(m+1)/2$ homodyne parameters. At least $m-1$ of the scalar squeezing blocks must have strictly smaller determinant than the covariance-only optimal precision.

These are partial results. In particular part 1 compares against the optimum at the preceding odd size, which may itself be unknown. The question beyond these regimes remains open here.

[Yu] established several exact regimes and the large-copy threshold. [S] proved the full two-mode identity and the all-copy bound through $\sqrt3$. Our first tool is a **conditional multimode extension** of [S, §2]'s two-mode chord argument. We retain its determinant geometry and provide the additional admissibility argument for a large residual block. We find qualifying splits by a phase pencil and by adjoining an optimal output. To settle the remaining low-noise case we use the imaginary parts of the dark rows dropped in [S, §§3–4].

## 2. Precision coordinates

It suffices to take pure seeds. Williamson decomposition gives a smaller pure seed and the larger seed adds parameter-independent noise, which cannot increase classical Fisher information (conditional expectation of the score). The pure normal form gives a compact closure consisting of
$$
 K=O\operatorname{diag}(a_i,b_i)_{i=1}^m O^T,\qquad
 a_i=1/(\nu+z_i),\quad b_i=z_i/(1+\nu z_i),\quad 0\le z_i\le1 ,
 \tag{1}
$$
with $O$ orthogonal symplectic, equivalently a complex unitary $U$ with each complex entry represented by its real rotation and scale. Zero $z_i$ is a homodyne limit. Positive parameters are dense and all maxima in this closure are attained. Alternatively, diagonalize a positive symmetric symplectic matrix in orthonormal reciprocal pairs related by $\Omega$. See [Yu, §2] and [S, §1].

Set $c=1/(\nu^2-1)$, $d=c\nu$, and $W=dI-K$. Equivalently
$$
            K\succeq0,\qquad W>0,\qquad W\Omega W=c^2\Omega.
 \tag{2}
$$
Indeed $d-a_i=c(1+\nu z_i)/(\nu+z_i)$, $d-b_i=c^2/(d-a_i)$, with $(d-a_i)/c$ ranging over $[1/\nu,1]$. Conversely use reciprocal pairs for $W/c$ and $W\le d I$.

For a specified real output, taken first, let $p_i=|U_{1i}|^2$ and $k_i$ be the rotation of $\mathrm{diag}(a_i,b_i)$ by the phase of $U_{1i}$, arbitrary if $p_i=0$. Then
$$
 k=K_{11}=\sum p_i k_i,\qquad (K^2)_{11}=\sum p_i k_i^2,
 \quad t(k)=d\operatorname{tr}k-c,\quad t(k_i)=\det k_i=:D_i .
 \tag{3}
$$
Both $D_i$ and $1/a_i$ increase with $z_i$, strictly on the full interval since $D_i=z_i/[(\nu+z_i)(1+\nu z_i)]$ and its derivative has sign $1-z_i^2$. Also $g=\det(dI-k)-c^2=\det k-t(k)\ge0$ by $W+ic\Omega\succeq0$ and compression.

## 3. A conditional splitting lemma

Consider a **dark** output, put first by permuting modes. Use blocks
$$
 K=\begin{pmatrix} k&Y\\Y^T&r\end{pmatrix},\qquad
 W=\begin{pmatrix} w&-Y\\-Y^T&W_2\end{pmatrix},\quad w=d I-k .
$$
First take all $z_i>0$. Put $\Sigma=k-Yr^{-1}Y^T$. We claim that
$$
       f(k):=\det(k-\Sigma)-g\le0
       \quad\Longrightarrow\quad
       \mathcal J(K)\le C+G_{m-1}(u),
 \tag{4}
$$
where $\mathcal J$ denotes the displayed objective in §1. Moreover, in case of equality, $k$ belongs to the convex hull of the scalar covariance-only optimizers. Both conclusions extend to limits of qualifying positive-parameter matrices. The split is always in a real output basis, so the covariance derivative stays block diagonal. The other outputs may carry a mean derivative of the form $o\otimes u$ for a real unit vector $o$, since they can be remixed.

If $g=0$, a null vector of $w+icJ$ is annihilated by $Y^T$ by positivity of the full Hermitian matrix. Its real and imaginary parts are independent since $w>0$. Thus $Y=0$ and the claim follows. Assume $g>0$.

### 3.1 Two simultaneous rank updates

For a real symmetric $2\times2$ matrix $n$ with $\det n=-g$, the equation $\det(w-\tau n)=c^2$ has roots $\tau_+,-\tau_-$, both magnitudes positive with product one. At either root $w'=w-\tau n>0$ by continuity and positivity of the determinant between the roots. Take
$$
        k'=k+\tau n,\qquad r'=r+\tau^{-1}Y^Tn^{-1}Y .
 \tag{5}
$$
Then $W_2'=dI-r'$ is positive and satisfies (2)'s symplectic identity on the remaining modes. In detail write $\Omega_2$ for their form and $D=(w-w')^{-1}$. Expand $W_2'=W_2-Y^TDY$, using
$wJY+Y\Omega_2 W_2=0$ and $Y\Omega_2Y^T=c^2J-wJw$. The error in $W_2'\Omega_2 W_2'=c^2\Omega_2$ is $Y^T E Y$, with
$$
       E=-J+JwD+DwJ+D(c^2J-wJw)D,\qquad
       D^{-1}E D^{-1}=c^2J-w'Jw'=0 .
$$
Hence $W_2'$ is nonsingular. It has at most one negative eigenvalue by the inertia of the rank update. A symmetric matrix satisfying this symplectic identity has negative eigenvalues in pairs, since an eigenvector at $\rho$ is paired by $\Omega_2$ with an orthogonal one at $c^2/\rho$. Thus $W_2'>0$.

For the remaining positivity conditions, define on all symmetric two by two matrices
$$
          f(x)=t(x)-\operatorname{tr}(\operatorname{adj}(\Sigma)x)
                           +\det\Sigma .
$$
This agrees with (4) at $k$, and $f(k')=\det(k'-\Sigma)$. The condition $k'\succeq0$ is $t(k')\ge0$, since $\det k'=t(k')$ and a nonnegative determinant gives positive trace here. For $r'$, the Schur determinant identity is
$$
      \det(k-k')\det r'=\det r\,\det(\Sigma-k').
$$
As $\det(k-k')<0$ and $r>0$, $f(k')\le0$ is equivalent to $r'\succeq0$: the update of $r$ has at most one nonpositive eigenvalue, by restriction to a codimension-one positive subspace. This inertia check replaces a scalar residual-block argument.

### 3.2 A plane of admissible updates

Following [S, §2], take the two-dimensional plane $\operatorname{tr}(Un)=0$, here using a local positive matrix
$$
        U=t(k)(dI-\operatorname{adj}\Sigma)-f(k)dI
$$
unrelated to the unitary of §2. It is positive definite since $t(k)>0$, $f(k)\le0$ and $0<\Sigma\le k\le I/\nu<dI$. Along the plane $t(k)f(k')=f(k)t(k')$. If $f(k')\ge0$, the matrix $k'-\Sigma$ is semidefinite. The possibility $k'\le\Sigma\le k$ would imply $\det w'\ge\det w>c^2$, impossible. Thus $k'\ge\Sigma$ in that case. It follows that $t(k')\ge0\ge f(k')$ throughout the two chord endpoints on this plane, also when $f(k)=0$.

### 3.3 Bounding the coupling

Write $\mathcal J_1,\mathcal J_2$ for the separate block objectives, with covariance derivatives $H,H_2=I_{m-1}\otimes H$, respectively. The cross term in $\mathcal J$ is $\operatorname{tr}(H X)$, $X=YH_2Y^T$. Take probabilities $\tau_-/(\tau_++\tau_-),\tau_+/(\tau_++\tau_-)$ at the two roots for $k'$. They give the scalar increment parameter mean zero and second moment one. Use **interchanged** probabilities for the reciprocal increments of $r'$. Thus for any such $n$
$$
 \begin{split}
 C-\mathcal J_1(k)&\ge \tfrac12\operatorname{tr}[(nH)^2],\\
 G_{m-1}(u)-\mathcal J_2(r)&\ge\tfrac12\operatorname{tr}[(n^{-1}X)^2].
 \end{split}
 \tag{6}
$$
One may maximize these two bounds separately. For completeness choose a determinant-one matrix $L$ with $L^T U L=\sqrt{\det U}\,I$, and put $n=L n_0 L^T$. Now $n_0$ is traceless symmetric with eigenvalues $\pm\sqrt g$. For symmetric $A$,
$$
 \max_{n_0}\tfrac12\operatorname{tr}[(n_0 A)^2]
       =\tfrac g2\operatorname{tr}(A^2)
$$
by diagonalizing $A$ and taking $n_0$ diagonal there, or using the two-dimensional trace-determinant identity. Since $n_0^{-1}=n_0/g$, the two maxima in (6) sum to
$$
 \tfrac g2\|L^THL\|_F^2+\tfrac1{2g}\|L^{-1}XL^{-T}\|_F^2
          \ \ge\ \operatorname{tr}(H X).
$$
This proves (4). More precisely $C+G_{m-1}(u)-\mathcal J(K)$ dominates the nonnegative difference between $C$ and the average of $\mathcal J_1(k')$ on a maximizing first chord. The average precision of this chord is $k$. By compactness the same conclusion holds at any qualifying limit, including singular $K$ and vanishing chord weights. If equality holds, every endpoint of positive limiting weight maximizes the scalar objective. This proves the convex-hull assertion.

## 4. A phase test and the even step

Here is a way to find a qualifying output even though (4) can fail for a prescribed one. Use (1)–(3) with positive parameters. Write
$$
 \bar D=\sum p_i D_i,\qquad B_0=\sum p_i k_i/D_i,\qquad
 V=k-\bar D B_0 .
$$
Since $\Sigma^{-1}=(K^{-1})_{11}=\operatorname{adj} B_0$, direct two by two expansion gives
$$
         \bar D \det(\Sigma^{-1}) f(k)=\det V-g .
 \tag{7}
$$
Here $\operatorname{tr} V=c(1-\bar D\sum p_i/D_i)/d\le0$ by (3). Thus it suffices to find a unit vector $e$ with
$$
      e^T V e=\sum p_i(D_i-\bar D)\frac{e^T k_i e}{D_i}\ge0.
 \tag{8}
$$
If all nonzero row entries except possibly one at a **largest** $D_i$ have the same complex phase modulo $\pi$, choose $e$ along the common $b_i$ direction. The ratio in (8) is $1/a_i$ except possibly for the exception, where it is at least $1/a_i$. Its coefficient there is nonnegative. The sum with $1/a_i$ everywhere is nonnegative as a covariance of two increasing functions of $z_i$. Equal determinants on the row support also suffice regardless of phases, since $V=0$. These tests persist by approximating all zero parameters by a common small positive one, keeping the unitary fixed.

Now let $m$ be even and fix any compact pure measurement, bright output first. Delete the bright row and a column of largest $D_i$ from the complex unitary. Call the resulting square matrix $A$. The real determinant
$$
                      \det\Im(e^{-i\psi}A)
$$
changes sign under $\psi\mapsto\psi+\pi$ because $m-1$ is odd, or is already zero. At a zero, a real unit left kernel vector gives a real combination of dark rows with exactly the required common phase off the deleted column. Complete to a real orthogonal basis there and apply (4). The opposite inequality follows by appending a dark output. This proves part 1.

## 5. Testing an optimizer with one more output

Assume a strict increase at $m\ge2$, so $G_m(u)>G_{m-1}(u)+C$, and assume the scalar covariance optimizer $k_0$ is unique. Take any compact pure optimizer of $G_m(u)$, and write $h$ for its count of zero $z_i$'s. By part 1, $m$ is odd. **No dark direction can qualify for (4).** In particular
$$
                              2h\le m+1 .
 \tag{9}
$$
Otherwise, cancelling the $m-h$ finite columns uses at most $2(m-h)<m-1$ real constraints on the dark rows. A nonzero such combination is supported only on equal determinants, qualifying by §4.

Append $k_0$ as a dark output. Mix any original real unit dark direction $a$ with this auxiliary, using coefficients $\sqrt p,\sqrt{1-p}$, $0<p<1$. The joint score remains $G_m(u)+C$. If the mixed output qualifies for (4) in size $m+1$, equality in that lemma forces its diagonal block $(1-p)k_0+p k_a$ to equal $k_0$, where $k_a$ is the original block on direction $a$. Hence $k_a=k_0$, giving $g=0$ and complete decoupling already in size $m$, impossible by strict increase. Thus **no such mixed output can qualify**. We use this observation three ways.

### 5.1 Homodyne auxiliary

If $k_0$ is homodyne, suppose $h\le m-2$. We can require the $h$ homodyne entries in $a$'s row to have the auxiliary phase modulo $\pi$, using just $h$ homogeneous real constraints on $m-1$ unknowns. If the row has no finite components it already qualifies. Otherwise take $p$ so small that the mixed $\bar D$ is below the smallest positive $D_i$ in the row. Approximate all zero parameters, auxiliary included, by the same small positive number. This preserves the strict comparison. Choose the common minor direction $e$ of the formerly homodyne entries. For all finite components the coefficient in (8) is positive so replacing the ratio by $1/a_i$ can only decrease the sum. The other ratios equal $1/a_i$. The monotone covariance argument proves qualification, a contradiction. Therefore $h\ge m-1$. Combined with (9) and odd parity this forces $m=3,\ h=2$.

If homodyne attains $C$ nonuniquely, approximate $H$ by increasing the magnitude of a principal eigenvalue of largest absolute value while keeping its axis fixed. Indeed for $P\ge q$ the squared eigenvalues of $H$,
$$
        C=\max_{z\in[0,1]}(P a^2+q b^2)/2 .
 \tag{10}
$$
To see this, diagonalize $H$. Then $\frac12\operatorname{tr}(kHkH)\le\frac12\operatorname{tr}(H^2 k^2)\le(Pa^2+qb^2)/2$, attained by alignment. Raising $P$ strictly favors the homodyne choice over every $z>0$ and fixes the maximizing axis. The reduction to $G_3$ passes to the limit by compactness and continuity. For $\nu\le1+\sqrt2$ homodyne attains (10) because $a^2+b^2=4\kappa^2-4d\kappa+2c$ is convex in $\kappa=(a+b)/2\in[1/(2\nu),1/(\nu+1)]$, and its two endpoint values obey $2/(\nu+1)^2\le1/\nu^2$. Split $P a^2+q b^2=q(a^2+b^2)+(P-q)a^2$. This proves part 3.

### 5.2 Nonsingular auxiliary

Let $D_0=\det k_0>0$. If $2h<m-1$, a dark real direction can avoid all zero-parameter columns by cancelling their real and imaginary parts. In that row only finite squeezings remain. If its atoms all equal $k_0$, it already decouples. Otherwise in the mixed row of §5 we have $V=O(p)$ and $g\ge c' p$ for some $c'>0$ at small $p$. In fact
$$
 g=\sum_{i<j}p_i p_j[-\det(k_i-k_j)]
$$
for all the atoms in the mixed row, auxiliary included, by the quadratic determinant identity for $w_i=dI-k_i$ with common determinant $c^2$. Each summand is nonnegative and strictly positive for distinct atoms of positive weight: unequal positive matrices of equal determinant are incomparable. Thus (7) holds with negative right side for small $p$. Unused zero columns can be approximated without changing these row computations. This contradiction gives $2h\ge m-1$.

Finally, if at most $m-2$ original columns have $D_i<D_0$, impose the phase of $k_0$'s principal precision axis on just those columns of a dark row, one real constraint per column. Choose $e$ along the minor axis of $k_0$. All columns with $D_i\le D_0$ have ratio $1/a_i$ or larger, with equality for $D_i<D_0$, and the auxiliary ratio is $1/a_0$. To check the sign even with ties, write (8) for the mixed distribution as
$$
 p\sum_i p_i(D_i-D_0)(\lambda_i-\lambda_0)
   -p^2\left(\sum_i p_i(D_i-D_0)\right)
           \left(\sum_i p_i(\lambda_i-\lambda_0)\right),
 \quad\lambda_i=e^Tk_i e/D_i,\quad\lambda_0=1/a_0 ,
$$
where now $p_i$ are the normalized weights in the original row. The first coefficient is strictly positive if any participating determinant differs from $D_0$, by strict increase of $1/a_i$. The ratios have finite limits also for the aligned zero parameters when approximated as before. Choose $p$ small and then the approximation small. If all determinants on the support equal $D_0$, qualification is immediate. This rules out the assumed column count and proves part 4.

## 6. A phase loss in the remaining low-noise configuration

Assume $1<\nu\le2$. As in §5.1 it suffices by continuity to consider $P>q$, so homodyne is the unique covariance optimizer. If the formula ever fails at fixed $u$, there is a strict increase, necessarily at $m=3$ with exactly one finite squeezing. We prove the desired upper bound for **any** such configuration, allowing any number of other homodyne columns.

For this section only, normalize all precisions by multiplying by $\nu$ (and the whole score by $\nu^2$, so the mean term becomes $2\nu u^Tk u$). Write $a,b$ for the normalized eigenvalues of the sole finite column, so $1\ge a\ge b>0$, and $(1,0)$ for every homodyne column. Denote the squared eigenvalues of $H$ still by $P,q$, with axes ordered as in (10), and the original signed eigenvalues by $h_1,h_2$.

For output $j$ let $\mathbb E_j$ average the corresponding rotated normalized atoms of (3) with weights $|U_{ji}|^2$. Put $\bar k=\mathbb E_1 k_i$, and set $A_0=\nu^2/(\nu^2-1)$. For an atom $k$, $\kappa=\operatorname{tr}k/2,\ x=k_{11},\ y=k_{12}$, we have
$$
 \det k=A_0(2\kappa-1),\quad
 \operatorname{tr}k^2=4\kappa^2-2A_0(2\kappa-1),\quad
 (k^2)_{11}=2\kappa(x-A_0)+A_0 .
 \tag{11}
$$
These follow from (3) and Cayley–Hamilton. Use [S, §4]'s two-point scalar comparison: keep $\bar\kappa,\bar y$ and vary $x$ on the two determinant roots from (11) at this trace. They bracket $\bar x$ since $\det\bar k\ge A_0(2\bar\kappa-1)$. Both are physical since their eigenvalues are the pure pair at that trace, which is in the allowed interval. Choose weights giving mean $\bar k$, with a single point if the roots coincide, and denote this average by $\mathbb E'$.

By expanding in the axes of $H$, for normalized joint precision $K$ the normalized covariance score is exactly
$$
 \sum_j \mathbb E_j\left[\tfrac q2\operatorname{tr}k^2+
                  \tfrac{P-q}2(k^2)_{11}\right]
       -\tfrac{(h_1-h_2)^2}{2}\sum_{j,l}(K_{jl})_{12}^2 .
 \tag{12}
$$
Here $K_{jl}$ is a two by two output block. This is the atom identity in [S, §3]. Compare to the scalar law $\mathbb E'$ on output 1 and aligned homodynes on all others. They preserve the mean term and pay only the $j=l=1$ penalty, which is unchanged. For the trace-square term, (11) decreases with $\kappa$ on $[1/2,\nu/(\nu+1)]$ when $\nu\le2$. The comparison thus pays at least the finite column's trace-square on the bright output and the full maximum on the others, which suffices by unitarity.

It remains to bound the $(k^2)_{11}$ term. Write $p_i=|U_{1i}|^2,\ \phi_i=\arg U_{1i}$, and use subscript $f$ for the finite column. Put $T=a+b-1\ge0$. The bright deficit of the comparison relative to the original atoms, by (11), is
$$
 2\operatorname{Cov}_1(\kappa,x)
      =T p_f\sum_{i\ne f}p_i(x_f-x_i).
$$
For any homodyne column $i$,
$$
 x_f-x_i=b+(a-b)\cos^2\phi_f-\cos^2\phi_i
       \le b+(a-b)|\sin(\phi_f-\phi_i)|.
$$
The dark surplus of the comparison is exactly
$$
 (1-p_f)(1-a^2)+
 \sum_{j>1,i}(a_i^2-b_i^2)(\Im U_{ji})^2
 \ \ge\ (1-p_f)(1-a^2)+(a^2-b^2)
               p_f\sum_{i\ne f}p_i\sin^2(\phi_f-\phi_i).
 \tag{13}
$$
Indeed the second term on the left is at least $a^2-b^2$ times the squared imaginary norm of the dark rows. To bound this norm put $s=|\sum_i U_{1i}^2|$. The dark square block of the symmetric unitary $UU^T$ has singular values one with multiplicity $m-2$ and $s$ once, by deleting one row and column and using unitarity. Its real trace is therefore at most $m-2+s$. The squared imaginary norm of the dark rows is at least
$$
       (1-s)/2\ \ge\ (1-s^2)/4
          =\sum_{i<l}p_i p_l\sin^2(\phi_i-\phi_l),
$$
proving (13).

For $0\le z\le1$ we claim
$$
 T[b+(a-b)z]\le1-a^2+(a^2-b^2)z^2.
 \tag{14}
$$
Completing the square costs at most $T^2/4$, also valid for $a=b$. Since $b=(1-a)/(1-(1-\nu^{-2})a)$, we have $b\le4(1-a)/(4-3a)$, $T\le3a(1-a)/(4-3a)$ and $T\le1/3$. Thus
$$
 \frac{Tb}{1-a}\le\frac{12a(1-a)}{(4-3a)^2}\le3/4,\qquad
 \frac{T^2}{4(1-a)}\le1/4 .
$$
The first upper bound follows from $3(4-3a)^2-48a(1-a)=3(5a-4)^2$ and the second uses $T/(1-a)\le3$. This proves (14). Multiply by $p_f p_i$, sum, and use $p_f(1-p_f)\le1-p_f$. The dark surplus covers the bright deficit. This finishes (12)'s comparison and excludes the last possible strict increase, proving part 2.

## References

- [N] J. Navarro, S. Morelli, M. Sanz and M. Mehboudi, [On super additivity of Fisher information in fully Gaussian metrology](https://arxiv.org/abs/2512.20534). Displacement concentration and the single-moment setting.
- [Yu] H.-M. Yu, [#11452](https://github.com/OpenRSI-Foundation/physics-commons/issues/11452), [pinned proof](https://github.com/hmyuuu/OP/blob/20bd65ab0d073816a93ca868bc7482e28bd2093f/problems/pc-091212-mixed-gaussian-displacement/proof.md). The master bound, threshold and special cases.
- [S] [#11745](https://github.com/OpenRSI-Foundation/physics-commons/issues/11745), [pinned proof](https://github.com/sultan11th/physics-commons-research/blob/1c54d475f355c5abdc8bb07125bab95560741de7/pc-91212/proof.md). The two-mode chord, atom comparison and the all-copy result through $\sqrt3$. The Schur sign for a preassigned split can fail beyond two modes.
- [Related rank-one derivation](https://github.com/LUOLINGc325/EDGE-Public/blob/d27b2509be22992211634793683041bf26fa37d1/papers/mixed-gaussian-finite-copy/paper.md), §3.1, for scope comparison.

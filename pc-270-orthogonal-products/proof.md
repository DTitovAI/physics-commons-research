# Three equal lower eigenvalues in arbitrary bipartite dimensions

Partial result for [PC-270](https://openrsi.foundation/openrsi-physics/#commons/p/PC-270). Follow-up to [Yu, Physics Commons submission 10876, fixed proof](https://github.com/hmyuuu/OP/blob/80d87e8ce0a4979fad283d853683d574389a5cc5/problems/PC-270/proof.md), especially Theorems 1 and 2 and §4. For the relation to earlier work see the [source notes](sources.md).

## Main calculation

Let $Q$ be any rank-three orthogonal projector on $\mathbb C^m\otimes\mathbb C^n$, $m,n\ge 2$. For $0\le t\le1$ consider $(I-tQ)/(mn-3t)$. The proof below gives absolute separability whenever
$$
  t\le\frac{1000000}{1502822}=0.6654147996\ldots
$$
Yu obtains $1000000/1502947=0.6653594571\ldots$. The absolute PPT boundary is $2/3$. For instance $t=3327/5000$ lies strictly between those two sufficient bounds. Here $Q$ specifies the subspace with the lower eigenvalue. Absolute separability means separability for every choice of that subspace. In particular the argument leaves the interval between our sufficient value and $2/3$ undecided in general.

The new step relative to Yu's proof is a bound on the **sum of the ten smallest eigenvalues** on $5\otimes5$. It replaces a count of the negative eigenvalues. We then give a different, conditional endpoint test in [defects.md](defects.md).

### 1. An orthogonal list of product vectors

Let $V$ be any three-plane on $5\otimes5$. We claim that $V^\perp$ contains at least twelve mutually orthogonal unit product vectors.

In a first-factor subspace of dimension $d\in\{5,4\}$, find a unit row $x$ such that the three columns $(\langle x|\otimes I)v_j$, for an orthonormal basis $v_1,v_2,v_3$ of $V$, have rank at most two. To see this, solve
$$
  (\langle x|\otimes I)\sum_{j=1}^3 c_j v_j=0
$$
with both $x$ and $c$ nonzero. Use the conjugates of the coordinates of $x$ in a basis of the prescribed subspace as complex variables. These are five homogeneous linear equations on a rank-one tensor in $\mathbb C^d\otimes\mathbb C^3$. The projective Segre variety has dimension $(d-1)+2\ge5$, so it meets the common zero space of the five forms by the projective dimension theorem. Equivalently one can apply the bilinear lemma proved in Yu §1. No genericity is needed, even at $d=4$.

Choose the first row in the full first factor, the second in the orthogonal complement of the first. Complete these two rows to an orthonormal basis arbitrarily. For each row use an orthonormal basis of the column complement in $\mathbb C^5$. The first two rows allow at least three columns each, the remaining three at least two each. All twelve selected products are orthogonal, since different rows are orthogonal even if their column bases differ. No common column basis is assumed.

One cannot require another rank drop on every remaining three-dimensional row space. Consider the three orthonormal vectors $v_j=\sum_{i=0}^2 |i,i+j\rangle/\sqrt3$ with $0\le j\le2$. After choosing the first two rows with indices 3 and 4, the row equation on the remaining coordinates is polynomial convolution. It asks for the product of two nonzero complex polynomials of degree at most two to vanish. Thus a third rank drop cannot be taken for granted. This does not prove optimality of twelve.

More generally, with $1\le k\le n$ take $k$ instead of three columns and choose low-rank rows as long as $d+k-2\ge n$. This gives at least
$$
 m(n-k)+\max(0,m+k-n-1)
$$
orthogonal products outside any $k$-plane. The case $k=1$ uses the kernel of a single matrix. The argument guarantees a list, not a complete product basis of the complement.

### 2. A spectral tail inequality

A trace-one block-positive $W$ is Hermitian and nonnegative on product vectors. Write its eigenvalues in descending order $w_i$. On $5\otimes5$ let $V$ be a top three-plane, $s=w_1+w_2+w_3$, $\mu=-w_{25}$. The rank-12 projection $R_0$ onto the product list has $\operatorname{Tr}(R_0W)\ge0$. The Ky Fan maximum on the invariant subspace $V^\perp$ gives
$$
 0\le\operatorname{Tr}(R_0W)\le\sum_{j=4}^{15} w_j,
 \qquad \sum_{j=16}^{25} w_j\le1-s .
$$
In particular, with $E=\sum_{j=4}^{24}w_j^2$,
$$
 E\ge\sum_{j=16}^{24}w_j^2\ge (s-1-\mu)_+^2/9. \tag{1}
$$
To see the spectral step directly, in the eigenbasis of $W$ the diagonal weights of $R_0$ on indices 4 through 25 lie in $[0,1]$ and sum to 12. Subtract $w_{15}$ from all those eigenvalues. Setting the first twelve weights to one and the others to zero can only increase the weighted sum. Adding back $12w_{15}$ gives the asserted bound.

The positive part matters for the second inequality. If $s-1-\mu>0$, the sum of the nine terms is negative with magnitude at least $s-1-\mu$. This argument does not require the nine eigenvalues to have the same sign. The denominator at this point in Yu §4 was 15.

### 3. Combining (1) with the two-copy bound

The trace-one section of the separable cone is the convex hull of the compact set of pure product projectors, so the cone is closed. Its dual is exactly the set of block-positive matrices. The trace normalization follows from the norm estimate in [the companion argument](defects.md). Thus the separability condition for all $Q$ is $t s\le1$ for every such $W$, by maximizing $\operatorname{Tr}(WQ)$.

We use [Yu's Theorem 1](https://github.com/hmyuuu/OP/blob/80d87e8ce0a4979fad283d853683d574389a5cc5/problems/PC-270/proof.md) for three equal deficits, which reduces the orbit condition to local sizes at most five. A [short derivation of this reduction](reduction.md) is included. An isometric local embedding into $5\otimes5$ adds zeros to the spectrum of $W$, preserves block positivity and can only increase $s$. The second input is Yu's inequality (1) of Theorem 2. The proof here does not presuppose Theorem 3. A derivation of the needed estimate, with marginal terms retained, is in [defects.md](defects.md).

Put $\delta=1-\operatorname{Tr}W^2\ge0$. With $M=300$, arrange all $w_iw_j$ for $i<j$ in descending order $z_i$. The entries $t_i=z_i+z_{M+1-i}$ sum to $\delta$, are symmetric, and satisfy $\sum t_i^2\le 2\delta^2$. Thus
$$
 \sum_{i=1}^3t_i\le \left(\frac3M+
 \sqrt{(3/2-9/M)(2-1/M)}\right)\delta\le L\delta,
 \qquad L=172322/100000 .
$$
Indeed apply Cauchy–Schwarz after centering the vector with weight $1/2$ on the first and last three positions and zero elsewhere.

Assume $s\ge 3/2$. Since $\operatorname{Tr}W^2\le1$, the sum of the top two entries is at most $\sqrt2$, so $u=(a,b,c)=(w_1,w_2,w_3)$ is strictly positive. Negative eigenvalues exist. Let $v$ list their magnitudes in descending order, padded by zeros. The sum of the largest three products is at least $(s^2-\|u\|^2)/2$. The three most negative products use either one, two or three distinct negative factors. With one the magnitude sum is at most $s\mu$. With two or three it is bounded by $(a+b)v_1+av_2$ or $a(v_1+v_2+v_3)$ respectively. These bounds follow by filling each selected negative column with its largest positive multipliers and assigning the largest column sum to $v_1$.

For the last two cases let $\ell=(a+b,a,0)$ or $(a,a,a)$ with extra zeros as needed. Maximizing $\ell\cdot v-L\|v\|^2$ gives
$$
 \frac12s^2+(L-1/2)\|u\|^2-\|\ell\|^2/(4L)\le L .
$$
The left hand side strictly exceeds $4Ls^2/9$ for nonzero $u$. Indeed, after subtraction its matrix is
$$
 (L-1/2)I+(1/2-4L/9)\mathbf1\mathbf1^T-G/(4L)
$$
with $G$ having leading block $\left(\begin{smallmatrix}2&1\\1&1\end{smallmatrix}\right)$ and zeros elsewhere, or $G=\mathrm{diag}(3,0,0)$. The respective leading principal minors exceed $(0.66,0.37,0.19)$ and $(0.52,0.42,0.26)$ componentwise by rational substitution. This contradicts $s\ge3/2$.

That leaves a single negative column. Using $\|u\|^2\ge s^2/3$ gives
$$
 (1+L)s^2/3+L\mu^2-s\mu+LE\le L .
$$
Set $a_0=s/(2L)$, $b_0=s-1>a_0$. For every real $\mu$,
$$
 (\mu-a_0)^2+(b_0-\mu)_+^2/9\ge (b_0-a_0)^2/10
$$
by Cauchy–Schwarz or minimization on the two half-lines. Combine this with (1) to obtain
$$
 f(s)=\left(\frac{1+L}{3}-\frac1{4L}\right)s^2
       +\frac L{10}\left(s-1-\frac{s}{2L}\right)^2-L\le0.
$$
Both terms increase for $s\ge3/2$. At $U=1502822/1000000$ the exact value is
$$
 f(U)=24489925225262711/10770125000000000000000>2/10^6.
$$
Thus $s<U$ and $t\le1/U$ suffices. [Exact checks](verify.py) verify the comparisons. [Lean](submission/Solution.lean) proves the final scalar bound independently, using a tangent at $3/50$ for the tail square. It does not prove the reduction or the operator inequalities.

### 4. What remains

The three largest eigenvalues of the partial transpose of a pure state have sum $a^2+ab+\max(b^2,ac)$, where $a\ge b\ge c$ are its leading Schmidt coefficients, padded with zeros. This follows from the diagonal and two-dimensional exchange blocks, with zeros for any missing terms. For $b^2$ as the maximum the sum is at most $3(a^2+b^2)/2$. For $ac$ it is at most $a^2+\sqrt2a\sqrt{1-a^2}\le (1+\sqrt3)/2$. Equality $3/2$ is attained at $a=b=1/\sqrt2$. Transposing the trace pairing proves the APPT endpoint $2/3$.

The new bound removes about 4.23% of the gap in $t$ left by the cited inequality. The exact gain as a fraction of the old gap is $93750000/2214408217$. A better count alone cannot reach $2/3$ within this argument. Even replacing the denominator 9 by 1 in (1) leaves a strictly negative minimum in the scalar inequality at $s=3/2$. Additional structure is needed. Arbitrary spectra, including unequal deficits, are outside this claim.

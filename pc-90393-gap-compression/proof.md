# A sharp residual scale on odd coorbital rings with localized gap changes

Denis Titov · Independent researcher · Physics Commons PC-90393

## 1. Statement

Order any odd number $N\ge3$ of distinct sites on a circle counterclockwise. Write $h=2\pi/N$, $a_i=(\theta_{i+1}-\theta_i)/h$ (cyclic, lifted), and
$$
 L=\sum_i(-\log a_i)_+ .
$$
Only gaps shorter than the mean contribute. Let $F$ be the matrix in [PC-90393](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90393). For absolute positive constants $c,C$ independent of the gaps,
$$
 \dim\ker F>1\quad\Longrightarrow\quad L\ge c\log\log N-C. \tag{1}
$$
On the zero-sum subspace the pure force matrix $G$ below satisfies
$$
 \|Gv\|_2\ge c N e^{-CL}\|v\|_2. \tag{2}
$$
For bounded $L$ this gives the order $N$ lower bound asked about in [#3544, §6](https://github.com/H-Freax/physics-commons-submissions/blob/bef73791ad3964511962ff86e15788e3d3d0ebb9/PC-90393/submission/solution.md), on odd vectors in full-circle coordinates. Changing between half-ring and full-ring Euclidean norms costs only fixed factors.

We prove the corresponding lower bound for the **full** force on all zero-sum vectors whenever $\log N\ge A\exp(A L)$ for a sufficiently large absolute $A$ (see [stability and sharpness](stability.md)). For probability weights $p$ on a reflected set this gives
$
 \|Fp\|_2\ge c e^{-C L}\sqrt N\,D .
$
The power of $N$ for bounded $L$ is attained on rings whose only nontrivial symmetry is the specified reflection, even for $D\ge1/5$.

Thus no mirror imbalance, even a vanishingly small one, is possible for large odd rings with $L=o(\log\log N)$. Reflection anticommutes with $F$, and a mass vector and its distinct reflection of equal nonzero sum give two independent null vectors. No positivity or regularity hypothesis enters (1).

With $a_i\ge b>0$ one has $L\le b^{-1}\sum_i(1-a_i)_+$. Thus fixed-size defects on $o(\log\log N)$ gaps, with bounded total readjustment elsewhere and a fixed positive lower gap bound, are allowed. There can also be changes at every site. For bounded mass ratio the lower gap bound follows from the local pressure estimate of [#3542, §§3 and 7](https://github.com/hmyuuu/OP/blob/330beb6a7c149d3250b0ec7230dca38044f18a4c/problems/PC-090393-odd-coorbital-rings-bounds/proof.md). We do not need that estimate.

The starting points are the bordered Pfaffian positivity of #3542, §5 and the polygon symbol of #3544, Lemma 3.1. The new steps are a comparison of the sizes of Pfaffians under gap changes, simultaneous control of all even principal Pfaffians of the regular inverse, and an entrywise perturbation estimate. Proofs of the ingredients are included.

## 2. Reduction

For positive angular differences reduced modulo $2\pi$, set
$$
 g(t)=\frac{\cos(t/2)}{4\sin^2(t/2)},\qquad G_{ij}=g(\theta_j-\theta_i),\quad
 C_i=\cos\theta_i,\quad S_i=\sin\theta_i,\quad -F=G-CS^t+SC^t .
$$
Diagonals of $G,F$ are zero. Use dimensionless matrices
$$
 Q=h^2G,\qquad B(Q)=\begin{pmatrix} Q&{\bf1}\\-{\bf1}^t&0\end{pmatrix},
 \quad p(Q)=\operatorname{Pf} B(Q),\qquad H=(B(Q)^{-1})_{1:N,1:N}.
$$
Subscript 0 denotes the regular polygon with the same starting angle. Positive absolute constants in estimates can change from line to line. We prove
$$
 p(Q)\ge e^{-L}p(Q_0)>0,\qquad \max_{ij}|H_{ij}|\le C_* e^{C_* L}. \tag{3}
$$
Block multiplication gives $H\mathbf1=0$ and $HQv=v$ if $\mathbf1^tv=0$. Thus (3) implies (2) since $\|H\|_{2\to2}\le N\max|H_{ij}|$.

If $\ker F$ has dimension greater than one, take a nonzero zero-sum vector $v$ in it. Then
$$
 v=h^2(HC\,S^tv-HS\,C^tv).
$$
The two moments cannot both vanish. Taking each moment and using skew symmetry gives
$$
 1=h^2 S^t H C . \tag{4}
$$

## 3. Lower bound for the denominator

The integral representation in #3544 follows by differentiating the beta integral
$\int_0^\infty y^{t/(2\pi)-1}/(1+y)\,dy=\pi/\sin(t/2)$ after $y=\exp(2\pi s)$. With $d$ the forward length in units of $h$ this gives
$$
 h^2 g(hd)=\int_0^\infty \frac{x}{1+e^{-Nx}}
 \left(e^{-xd}-e^{-x(N-d)}\right)dx. \tag{5}
$$
For each cyclic list $J$ of consecutive sites, let $E_J$ have entries $+1$ in forward list order, $-1$ in reverse order, zero elsewhere. Include all $N$ possible starting points of a full list. For fixed $x>0$ place independent cuts in gaps $i$ with probabilities $b_i=1-e^{-xa_i}$. If there are cuts, form the lists between successive cuts. The expected sum of their $E_J$ is the matrix in parentheses in (5). Indeed the probability of no cut on the forward arc and at least one on the other is $e^{-xd}-e^{-Nx}$, and the reverse term cancels the common subtraction. A proper list has weight
$$
 w_J(x)=e^{-x d_J} b_{\rm in} b_{\rm out}
$$
with $d_J$ its internal span and the factors at its two end gaps. A full list uses just **one** factor at its cut gap. After integration as in (5) all weights $w_J$ for lists of at least two sites are finite and positive.

The polynomial $p(\sum_J w_J E_J)$ has nonnegative coefficients by the twin-row argument of #3542. For a monomial of degree $(N-1)/2$ erase unused variables. At most $N-1$ gaps serve as ends of the remaining lists. Rotate an untouched gap to lie between sites 1 and 2 (even permutation). Those sites are consecutive together or absent together in every list. Subtract row 1 from row 2 and the matching columns. Expanding the second row factors out the sum of weights of the lists containing both sites, with positive sign. Apply the same argument to the inherited lists on the remaining odd set, with base bordered Pfaffian 1. Treat inherited variables separately even if their restrictions agree. Disjoint adjacent pairs with one unpaired site give a strictly positive term.

At regular spacing use the positive monomials with probabilities proportional to their values. This distribution is rotation invariant. For any fixed list length, the cyclic average of $\log(w_J/w_J^0)$ is at least $-2L/N$. Indeed, first use Jensen for the log of the integral ratio, averaging the pointwise log ratio against the normalized regular integrand. Its density depends only on the length. At fixed $x$ the mean change in $-xd_J$ over rotations is zero. At each end,
$$
 (1-e^{-xa_i})/(1-e^{-x})\ge\min(1,a_i)
$$
by concavity. Full lists give an even better bound. Jensen once more, this time for the ratio of polynomial sums, gives $\log(p(Q)/p(Q_0))\ge -(N-1)L/N$.

## 4. Perturbation cost

Let $E=Q-Q_0$ and $r_i=\sum_j|E_{ij}|$. For every fixed $A>0$ we claim
$$
 \sum_i\log(1+A r_i)\le C_A L. \tag{6}
$$
Take the forward exponential in (5). At distance $k$ steps put $d_{ik}=\sum_{j=0}^{k-1}a_{i+j}$. Dropping the denominator bounds the absolute difference by $|d_{ik}^{-2}-k^{-2}|$ by monotonicity of the exponential. For $d_{ik}\ge k/2$ this is at most $16|d_{ik}-k|/k^3$. Summing over $i$ costs at most $16k^{-2}\sum_i|a_i-1|\le32k^{-2}L$, since excess equals deficit. Sum over $k$.

For the remaining terms put $m_i=\min_{1\le k<N}d_{ik}/k$. Their row cost is at most $\mathbf1_{m_i<1/2}(\pi^2/6)m_i^{-2}$. For any $t>0$, each $i$ with $m_i<t$ starts a block in which more than half the gaps are $<2t$. Select disjoint witness blocks greedily in descending length. Every discarded block meets one at least as long and lies in its threefold enlargement. Thus
$$
 \#\{i:m_i<t\}\le6\#\{i:a_i<2t\}.
$$
For $t=1/2$ use instead that more than a third of each block is below $3/4$, giving $\#\{i:m_i<1/2\}\le9L/\log(4/3)$. Integrating the first bound at $t=e^{-s}/2$ over $s>0$ bounds $\sum_i(\log(1/(2m_i)))_+$ by $6L$. These estimates control the sum of the log costs of the bad rows. Repeat in reverse order for the other exponential, using $1+x+y\le(1+x)(1+y)$ for nonnegative numbers. This proves (6), including arbitrarily compressed gaps.

## 5. Numerators and conclusion

[The regular inverse lemma](regular.md) gives an absolute $A\ge1$ with
$|\operatorname{Pf}((H_0)_{U,U})|\le A^{|U|/2}$ on every even subset. Expand $p(Q_0+E)/p(Q_0)$ in individual skew pairs of $E$. Terms correspond to matchings. For a fixed matching on $U$, the absolute coefficient is $|\operatorname{Pf}((H_0)_{U,U})|$. Indeed the complementary Pfaffian occurs divided by $p(Q_0)$, and squaring this assertion gives Jacobi's complementary minor identity for the invertible bordered matrix. The same expansion with an extra variable on edge $ij$ and differentiation in that variable at zero gives
$$
 \frac{p(Q)}{p(Q_0)} |H_{ij}|
 \le A \prod_i(1+A r_i).
$$
The marked edge costs one factor $A$. Orient each remaining edge by increasing index and allow arbitrary choices in each row, an upper bound. The derivative formula also follows by differentiating the determinant square. Sections 3–4 imply (3).

Finally the regular first harmonic estimate in the lemma gives $\|H_0 C_0\|_\infty\le C_*N/\log N$. The maximum displacement from the regular angles is at most $2h L$, so
$$
 \|H_0 C\|_\infty\le C_*(N/\log N+L).
$$
The bordered resolvent identity reads $H=H_0-HEH_0$. By (6), $1+\sum r_i\le\prod(1+r_i)\le e^{C_*L}$. Using (3) therefore gives
$$
 |h^2 S^t H C|\le C_* e^{C_* L}(1/\log N+L/N)
             \le C' e^{C'L}/\log N .
$$
Together with (4) this proves (1). This argument does not bound $L$ for arbitrary positive equilibria. [#3587](https://github.com/OpenRSI-Foundation/physics-commons/issues/3587) separately addresses the original exact question via a cut current. Our distinct contribution concerns geometry, the full linear operator including signed inputs, and the sharp quantitative cost of imbalance.

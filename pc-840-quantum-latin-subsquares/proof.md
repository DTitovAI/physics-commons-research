# A quantitative obstruction to extending pairs of quantum Latin squares

Denis Titov (Independent researcher). Partial result for Physics Commons PC-840.

At order ten, the pair exhibited by Han, Zang, Zhang and Tian cannot be extended by any third rank-one quantum Latin square. Even if both members of the pair may change, every completable pair moves at least one cell through an angle of at least \(\arcsin(1/\sqrt8)\). We also give a necessary condition on every possible triple: in every common \(3\times3\) block the total squared norm outside the best three-dimensional space for each square is at least \(14/3\) across the 27 entries. Existence of a triple is open.

## Common subsquare

Write \(P_x=|x\rangle\langle x|\) for a unit vector \(x\). A quantum Latin square of order \(n\) assigns unit vectors in \(\mathbb C^n\) to its \(n^2\) cells, with an orthonormal basis in each row and column. Two squares are orthogonal if their \(n^2\) cellwise products form an orthonormal basis of the tensor product.

Suppose \(Q^1,\ldots,Q^t\) are pairwise orthogonal squares. Let \(H=R\times C\), where both index sets have size \(m<n\). Suppose in each square \(a\) all entries of \(H\) belong to a fixed \(m\)-dimensional space \(T_a\). The spaces may be different. Write \(\Pi_a\) for the projection onto \(T_a\).

Each hole row and each hole column spans \(T_a\), since it consists of \(m\) orthonormal vectors there. Thus in the two arms, the cells with exactly one index in \(R,C\), one has \(\Pi_a q_s^a=0\) for every \(a\). For a pair \(a,b\), the \(m^2\) product vectors in \(H\) are an orthonormal basis of \(T_a\otimes T_b\). Every exterior cell is orthogonal to this entire product space. Its projection is \(\Pi_a q_s^a\otimes\Pi_b q_s^b=0\). Consequently at most one of the \(t\) projections can be nonzero at any exterior cell.

## The extension inequality

If \(G=(g_s)\) is a further square orthogonal to each reference square, then

\[
(t+1)\sum_{s\in H}P_{g_s}\ \succeq\ ((t+2)m-n)I_n. \tag{1}
\]

Fix a unit vector \(u\) and write \(p_s=|\langle u,g_s\rangle|^2\). These weights sum to one in each row and column and to \(n\) over the array. The product resolution of the identity for \(Q^a,G\), tested against \(\Pi_a\otimes P_u\), gives
\(\sum_s p_s\|\Pi_a q_s^a\|^2=m\).
For \(s=(i,j)\) let \(b_s={\bf1}_{i\in R}+{\bf1}_{j\in C}+\sum_a\|\Pi_a q_s^a\|^2\).
The preceding identities give \(\sum_s p_sb_s=(t+2)m\). The coefficient \(b_s=t+2\) on \(H\) and \(b_s\le1\) elsewhere. Therefore \((t+2)m\le n+(t+1)\sum_{H}p_s\), which proves (1) for all \(u\).

If \(m^2<n<(t+2)m\), the left side of (1) has rank at most \(m^2\), while the right side is positive definite. This excludes a further square without any assumption on the vectors it uses inside the hole. In particular \(t=2,m=3\) excludes the pairs at orders ten and eleven in the proof of Han et al., Theorem 3.7. Their three primed basis states stay inside a three-dimensional subspace by equations (8)–(9). [Published constructions](https://arxiv.org/html/2507.20154v1)

## Perturbations and approximate orthogonality

Suppose \(m^2<n\). Replace each \(q_s^a\) by any unit vector \(v_s^a\) with \(\|P_{v_s^a}-P_{q_s^a}\|_{\rm op}\le\epsilon\). Take any exact Latin square \(G\), regardless of its pairwise product tests. Set
\[
 F_a=\sum_s P_{v_s^a}\otimes P_{g_s},\qquad \delta_a=1-\lambda_{\min}(F_a).
\]
Each \(F_a\) has trace \(n^2\) in dimension \(n^2\), so \(0\le\delta_a\le1\). The following bound holds even without Latin conditions on the \(v_s^a\):
\[
m\sum_a\delta_a+\big((t-1)n+2m\big)\epsilon^2\ \ge\ (t+2)m-n. \tag{2}
\]

Choose \(u\) perpendicular to all \(m^2\) hole entries of \(G\), so the hole has zero \(p\)-mass. The arms have total mass \(2m\) and the outside-outside block has \(n-2m\). When \(q\perp T_a\),
\(\|\Pi_a v\|^2\le 1-|\langle q,v\rangle|^2=\|P_q-P_v\|_{\rm op}^2\).
The final identity follows by diagonalizing the difference on the span of \(q,v\). On the arms the sum of perturbed squared projections is at most \(t\epsilon^2\). On the outside-outside block it is at most \(1+(t-1)\epsilon^2\), since at most one original projection was nonzero (one may take \(0\le\epsilon\le1\)). On the other hand \({\rm Tr}((\Pi_a\otimes P_u)F_a)\ge m(1-\delta_a)\). Summing gives
\[
 tm-m\sum_a\delta_a\le 2mt\epsilon^2+(n-2m)(1+(t-1)\epsilon^2),
\]
which is (2).

At order ten this becomes \(3(\delta_1+\delta_2)+16\epsilon^2\ge2\). For the original pair, at least one product frame of any proposed third square has smallest eigenvalue at most \(2/3\), whereas an orthonormal product basis has frame operator \(I\). For an exactly completable pair, at least one squared cellwise overlap with the reference pair is at most \(7/8\). At order eleven the corresponding bounds are \(5/6\) and \(16/17\). These are guaranteed bounds. Attainment of the distance bounds is open.

## A block inequality for every exact triple

Take any \(k\ge2\) mutually orthogonal quantum Latin squares of order \(n\), any \(m\) rows and \(m\) columns, and an arbitrary rank-\(m\) projection \(\Pi_a\) for each square. Put \(x_{as}=\|\Pi_a q_s^a\|^2\), \(\ell_a=\sum_{s\in H}(1-x_{as})\), and \(L=\sum_a\ell_a\). Then
\[
 L\ \ge\ \frac{(n-m)((k+1)m-n)}{k}. \tag{3}
\]
No common subsquare is assumed. For \(n=10,m=k=3\) the right side is \(14/3\). In particular, at least one of the 27 squared norms outside its selected subspace is at least \(14/81\). Equivalently, if \(S_a=\sum_{H}P_{q_s^a}\) has eigenvalues in decreasing order, then \(\sum_{a=1}^3\sum_{j>3}\lambda_j(S_a)\ge 14/3\), by choosing the optimal projections separately.

To prove (3), write \(O\) for the outside-outside block. Each row and each column has \(x_a\)-sum \(m\). The total in either arm is \(\ell_a\), and the total in \(O\) is \(m(n-m)-\ell_a\). The product basis identity gives \(\sum_s x_{as}x_{bs}=m^2\) for \(a\ne b\). Hence
\[
\sum_{s\in O}x_{as}x_{bs}\le\sum_{s\in H}(1-x_{as}x_{bs})\le\ell_a+\ell_b .
\]
On each cell, \(\sum_a x_{as}\le1+\sum_{a<b}x_{as}x_{bs}\). For example, take independent Bernoulli variables with these means and use \(j\le1+\binom j2\) for their integer sum. Adding over \(O\) gives \(km(n-m)-L\le(n-m)^2+(k-1)L\), as claimed.

Equality in (3) is possible. For \(n=9,m=k=3\) take the classical squares with entries \(x+y,\ x+2y,\ x+\alpha y\) over \(\mathbb F_9=\mathbb F_3[\alpha]/(\alpha^2-2)\), encoded in the computational basis. On \(x,y\in\mathbb F_3\), the first two squares use three symbols, and the third uses all nine exactly once. With each projection onto the span of the three prime-field symbols, \(L=6\), precisely the bound in (3). This also realizes equality in (1), showing why the strict inequality \(m^2<n\) matters for its rank consequence. Sharpness of \(14/3\) at order ten is not asserted.

## Relation to existing work

Parker already excluded a classical third mate for an order-ten pair of classical squares with aligned order-three subsquares. His argument counts cells of classical transversals. Here the third square and reference entries may be complex superpositions. Equation (1) replaces classical counts by an operator inequality, and (2) also applies outside the exact subsquare family. [Parker, AMS Notices 1959, abstracts 564-71 and 564-77](https://www.ams.org/journals/notices/195912/195912FullIssue.pdf) · [Classical incomplete MOLS and the common-hole size bound](https://arxiv.org/abs/1410.6743)

Ball and Simoens pose the unrestricted quantum existence question at order ten in their discussion after Problem 17. Their problem allows any pair. The present exclusion applies to the common-subsquare family and a metric neighbourhood of it. [Ball and Simoens, §5](https://arxiv.org/html/2607.12933v1) · [Physics Commons PC-840](https://openrsi.foundation/openrsi-physics/#commons/p/PC-840)

# A quadratic fluctuation estimate for a gapped vector

This lemma uses only the original gap. Neither a gap along an interpolation of cutoffs nor clustering estimates are required.

Write $\langle\cdot\rangle$ for expectation in the unique ground vector $\Omega$ of $H=\sum h_Z$ of gap $\gamma$, with $|Z|\le2$ and incident bound $g$. Write $A\circ B=(AB+BA)/2$. A list of Hermitian operators $X_a$ centered in $\Omega$ has nonempty declared supports $S_a$ and weights $w_a\ge\|X_a\|$. Assume
$$
 M=\sup_x\sum_{a:S_a\ni x}|S_a|^{6} w_a<\infty.
$$
For real symmetric $J$ set
$$
 V=\frac12\sum_{a,b}J_{ab} X_a\circ X_b,\qquad
 s^2=\max\{\sup_a\sum_b J_{ab}^2 w_b,\ \sup_{a,b}|J_{ab}|^2\}.
$$
Then
$$
 \operatorname{Var}_\Omega V\le C(g,\gamma^{-1},M)\, n s^2 .                \tag{V}
$$
The constant is polynomial in $1+g,1+\gamma^{-1},1+M$. Supports may overlap, $J$ may have arbitrary signs and the terms need not commute.

## Proof

For Hermitian $O$ with a list of local pieces $O_i$ on $U_i$ use
$$
 \gamma\operatorname{Var} O\le
 \tfrac12\langle[O,[H,O]]\rangle\le
 C g\sum_x\left(\sum_{i:x\in U_i}|U_i|\|O_i\|\right)^2 .                 \tag{8}
$$
For the last inequality put $b_x=\sum_{i:x\in U_i}\|O_i\|$. With $U_i$ the inner support, $Z$ must hit $U_i$ and the outer support must hit $U_i$ or $Z$. The former count gives at most $Cg\sum_i |U_i|\|O_i\|\sum_{x\in U_i} b_x$, the latter $C\sum_Z\|h_Z\|(\sum_{x\in Z}b_x)^2$. Both are bounded as asserted. The other inequality follows by inserting $H-E_0$ between $O$ and $O$.

Set $Z_a=i[H,X_a]$, $Y_a=\sum_bJ_{ab}X_b$, $T_a=\sum_b J_{ab} Z_b$. All have zero expectation, including $Z_a$ by stationarity. Split $Z_a$ into terms indexed by $Z$ meeting $S_a$ with weights $2\|h_Z\| w_a$ and supports $S_a\cup Z$. Their incident moments through order five are at most $C g M$. Indeed if $x\in S_a$ the sum over $Z$ costs $g|S_a|$. If $x\in Z$, sum over the at most two overlap sites in $Z$ first. The total mass of these pieces at fixed $a$ is at most $2g|S_a|w_a$.

For the rows apply (8) with Cauchy–Schwarz per site, putting the **entire** size cost in the incident moment. For $Y$ use
$(\sum_{b:x\in S_b}|S_b|w_b |J_{ab}|)^2\le
 (\sum_{b:x\in S_b}|S_b|^3w_b)(\sum_{b:x\in S_b} J_{ab}^2 w_b/|S_b|)$.
For $T$ use power four instead of three on each piece and divide the second factor by the squared piece size. Summing over $x$ leaves the piece weight divided by its size. Summing over $Z$ is then bounded by $2g w_b$. Thus **both** squared row norms are at most $C s^2$.

By the derivation property $i[H,V]=\sum_a Z_a\circ Y_a$. The expectation of $[V,i[H,V]]$ is the sum of
$$
 \sum_{a,c}\langle([X_c,Z_a]\circ Y_c)\circ Y_a\rangle,\qquad
 \sum_{b,c}\langle([X_c,X_b]\circ Y_c)\circ T_b\rangle.                  \tag{11}
$$
In the second sum use symmetry to collect $\sum_a J_{ab}Z_a$. Apply the exact identity
$$
 (B\circ D)\circ E=(D B E+E B D)/2+[[B,D],E]/4 .                       \tag{12}
$$
The first pair of terms in (12) costs at most $Cs^2\|B\|$ for each pair of labels by the row bound on the two sides of the expectation. The sum of these commutator norms is $O(n)$, by overlap and the incident bounds. For the last term expand the two rows. Each product of their coefficients is bounded by $s^2$. The remaining absolute sum of nested commutator norms is $O(n)$. More explicitly, the four listed supports, after splitting each $Z_a$, must form a connected intersection graph, since each new set must hit the preceding union. Bound this indicator by the sum over the finitely many spanning trees. Root each tree, charge each child to a site of its parent, and sum leaves first. Each vertex pays at most its support size cubed times its weight, controlled by the incident moments, with one free root-site sum $n$. This works also for repeated labels, by allowing independent indices in an upper bound.

Insert (11) into the first inequality of (8) with $O=V$ and take absolute values. This proves (V). Integrals of lists follow by the same estimates with sums replaced by integrals. Centering a piece by subtracting its expectation on its declared support at most doubles its weight.

The use of **two** centered rows in (12) matters. Bounding either row by its operator norm in the sandwiched terms generally loses a power of the interaction range.

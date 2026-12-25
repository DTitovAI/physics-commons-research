# Scope and internal attempts to falsify the argument

## Quantifiers and source

In [Andreanov and Kallus, Section 2.4](https://arxiv.org/abs/1704.08156), the conjecture concerns all faces modulo the group. The separate optimality question in their concluding list is not needed here. The [Physics Commons statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-015652/) specifies the full symmetric matrix space. In [Manin and Marcolli, Conjecture 5.1](https://arxiv.org/abs/2212.05119) the vertex question includes effective determination. Section 5 of the proof gives a finite construction modulo re-description.

* Dimension, multiplicity and scale are arbitrary positive integers, positive integers and a positive real respectively. Only the leading block is forced positive definite. Section 2 treats singular forms with irrational null directions too.
* The same basis and the same shifts must bound all contacts simultaneously. Section 3 chooses them once per relative-interior representative. Permuting sites can only further identify orbits.
* Vertices alone would be insufficient. Section 4 reconstructs arbitrary faces locally and uses no assumption of boundedness.

## Separate checks

1. **Alternative bound without successive rounding.** For a translated contact, project its residual onto the real span of the first $i$ basis vectors. Write this projection in those original basis vectors and round those $i$ coefficients independently. A change using just this prefix leaves the perpendicular component untouched. Minimality forces the projection length to be at most $\sum_{j\le i}\|b_j\|/2$. Since $\|b_j\|^2\le h_j^2+\sum_{t<j}h_t^2/4$ and $h_t^2\le(4/3)^{i-t}h_i^2$ for $t\le i$, this independently gives a uniform bound on $|y_i|$. It is weaker in size but still proves finiteness. Rounding the entire vector at once would leave an uncontrolled ratio of the last to first orthogonal lengths.
2. **Unphysical example.** At level one take $d=1,m=3,Q=16,C=(1/2,-1/2)$ and $H$ of diagonal $-3$ and off-diagonal $-7/2$. Each single translation has two tight choices of the integer coordinate. The difference has one. The leading-only constraints have slack. Thus a positive semidefinite assumption on the whole form would lose valid examples. Independent large integer shifts give huge contact indices before reduction. A test that imposed the bounded list in the original coordinates would fail here.
3. **Rank and slack.** For $J=(I+\mathbf1\mathbf1^t)/2$ all differences of distinct members of the standard coordinate simplex are admissible and tight. The coordinate tests fix the diagonals and their differences fix the off-diagonals. This supplies a separate rank check. Diagonal leading forms with a single short direction test the opposite case of nonvertex faces.
4. **Finite test versus uniform list.** The small universal list suffices to generate candidates. The separate feasible-region test in Section 5 is essential because arbitrary intersections in that list need not be reduced.

The accompanying exact calculations illustrate these checks. They do not decide all dimensions. No claim of first discovery or external certification is made.

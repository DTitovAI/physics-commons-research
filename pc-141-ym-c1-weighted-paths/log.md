# Work log for YM-C1

The entries below summarize the mathematical work. The separate [technical extract](trace.jsonl) has UTC timestamps for the final verification commands. It omits the original searches, editing steps, intermediate calls and earlier trial outputs.

## Comparison

The block asks for a full-space gradient inequality throughout a closed interval. Di, Chen and Zhang each report bounds covering that interval. I used the version of Zhang linked in the [source list](README.md) as the baseline. The relevant comparison is between finite-volume bounds in the same metric. A spectral gap for a spatial transfer operator is a different quantity.

## Development and unsuccessful estimates

1. Replacing all response factors by one in (1) costs $9s/4$ per update, giving $9/8$ at $s=1/2$. A one-step bound using just $V\ge3.05s$ at full degree and $\operatorname{Var}X\le4s E X$ still costs about 1.01604 there. Neither proves contraction. These are tests of particular bounds.
2. Keep the mass of the product of squared responses and a field moment for every possible next site. The last response is determined before the next draw. Apply the mass estimate to diagonal terms and the earlier field moment only to cross terms. A distinguished ball occurs once among the six neighbors. Using its two missing transverse coordinates gives the half-weight in (3). Retaining the variance subtraction in (4) improves the chord estimate.
3. Extend the walk sum by four steps beyond the length-12 computation in Zhang. The previous two rows through length 12 agree. Both maximum-entry calculations at 16 give 104962792. The complementary choice of fiber then averages the two energy estimates.
4. The [final calculation](check_output.txt) gives positive margins in both recurrences. At $s=1/2$, they exceed 0.00113 and 0.00088, the lower bound on the base gap exceeds 0.499 and the final Hilbert–Schmidt expression is below 2420. We report 2500. At $s=1/4$ the expression is below 4.393.

## Checks intended to detect mistakes

The graph in [audit.py](audit.py) is built from all physical plaquettes rather than the outgoing dart rules. It checks incidence, coloring and finite counts on three tori including periods $(4,6,4,8)$. For the side-four cube the two length-eight return counts are 361 and 369. Ignoring windings would give 200 and 257. The scalar checks include two polynomial sign tests after $X=18z/(1+z)$. The upper-range certificate fails when $v$, $y$ or $C$ are changed separately to 0.30, 0.996 or 1250. At $t=0.182$ omitting the entire differentiated tail can hide a negative lower bound on the base gap.

For a limited check of the loop weights consider $j$ internally disjoint return paths on one common edge, with multiplicity $j$ on that edge and one on every path edge. Here $2\le j\le5$. Integrating interior spins reduces each path to four times its product of first character ratios times an endpoint dot product. Orthogonality on SU(2) forces the shared-edge order in each partition block to be no greater than the number of paths in that block. Equality of total orders forces equality in each block. At equality the highest symmetric power occurs once in the tensor product. Its Haar integral against the corresponding character is the orthogonal projection divided by its rank, up to unitary factors. Thus the absolute trace against the remaining unitaries is at most one.

Dividing by $4^j c^{j+\sum l_i}$ for path lengths $l_i$, the bound for a block of size $m$ is $(49/48)^{m-1}/m!$ by the character estimate in §5. The logarithm sums products with weights $(|\pi|-1)!$ over partitions $\pi$. The script counts ordered blocks and divides by their number. The tree budget from individual loops is $j^{j-2}(3/2)^{j-1}$, sufficient for $j=3,4,5$. At $j=2$ the direct upper bound is $145/96$. The long circuit traversing the common edge twice in the same direction contributes another $1/4$ to the majorant, making it $7/4$. This test covers one family of multiplicities only. The proof uses the general cluster argument of Zhang.

No official checker or independent expert verdict is claimed.

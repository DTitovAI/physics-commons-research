# Internal review and comparison

## Rechecking the dependence estimate by a different calculation

The essential risk is an additive error in the joint law of two very rare events. The proof requires a **relative** upper bound. Here is a second derivation for the regime used in the paper.

Condition on the two couplings in §3. Take a nonzero Walsh character of the off-diagonal Gram string. Its coefficient matrix over the binary field is an alternating $u$-square $K$ of rank $l\ge2$. On the product of the column spaces, write each column as a fixed translate plus a uniform element of $W$. The character exponent is a quadratic polynomial whose polar bilinear form is $K\otimes T|_W$, of rank $lh$. The absolute bias is at most $2^{-lh/2}$. Indeed square the average of the sign, replace the second argument by the first plus an independent increment, and average over the first argument. Orthogonality gives zero unless the increment lies in the radical. The affine shifts do not affect this bound.

The number of alternating forms of rank $l$ is at most
$4\cdot2^{l(u-l)}2^{l(l-1)/2}\le4\cdot2^{lu}$ by choosing the radical and then the form on the quotient. Fourier inversion therefore bounds the absolute **relative** deviation on every off-diagonal string by
$$
 4\sum_{l=2}^u 2^{l(u-h/2)} .
$$
Here $h\ge14t-4t=10t$ and $u=3t$. This is exponentially small in $t$ even for short distinct pairs, and exponentially small in $m$ for long pairs. This independent derivation gives the two estimates needed from (3), with no claim that it gives the identical numerical expression (1).

## Stress tests

* The bound cannot be applied to whole symmetric Gram matrices. For an alternating difference the diagonal is identically zero. Even the pair formed by deleting two core sites versus using their off-diagonal unit edge with zero loops has this defect. Independent diagonal switches in the fresh block restore the two independent diagonal strings. This randomization is legal for the existence theorem.
* One fixed measurement word need not have an invertible active submatrix. We modify only from the core and use the distance margin after repair. With a terminal-dependent repair the joint lift argument would require rechecking. The code is fixed independently of the graph. Repair does not inspect terminal incidence.
* The terms from identical words cost order $1/(Kp)$ in relative variance. It would be wrong to charge those words to the bound for short distinct pairs. Restricting to full-rank couplings protects the bound even for distinct pairs with defective joint lift.
* If a terminal equals a vertex used in a block for a different terminal set, the partitions change. The last union bound does not couple partitions. For a given terminal set we expose no fresh edges before the conditional estimate. Only one successful block is actually used.
* The converse uses all Pauli words, even singular ones and adaptive protocols, by taking one nonzero branch. The transversality cost is a single absolute factor. No random lower bound on size is used as a deterministic obstruction to a specially constructed graph.

## Literature scope

* [Ascoli et al., arXiv:2602.09049](https://arxiv.org/abs/2602.09049), v2, Theorem 1.1 and Conjecture 5.3. The conjecture concerns the existence of the leading constant for every target on prescribed vertices. We obtain the larger endpoint of the interval. The converse uses a related counting obstruction.
* [Tripodo, Hexagon 2612.00113v1](https://hexagonmath.org/pdf/2612.00113v1), §1 and the symplectic arguments. The stated two-point result allows choosing the vertices and fixes the edgeless graph. The stronger location precision in that problem is outside the present proof. The same numerical identifier on arXiv led to an unrelated text and was discarded.
* [Chao and Xu](https://arxiv.org/abs/2603.13600) study dependence on the edge density. [Cautrès et al.](https://arxiv.org/abs/2402.06260), [Claudet et al.](https://arxiv.org/abs/2309.09956) and [Bravyi et al.](https://arxiv.org/abs/2211.06497) provide background on vertex-minor universality and pairability. See the [specialized formulation](https://qiqc-op.com/problem/op_21cb3e1c3ed33976/) and [problem proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3035).
* A methodological connection to [my earlier work on independent corrections](https://github.com/OpenRSI-Foundation/physics-commons/issues/3244) is to keep the shared structure fixed and randomize only the remaining coordinates independently. Here the free coordinates are measurement axes. No previous triangle-network theorem is used as a graph theorem.

I found no earlier proof of the all-target threshold in the sources compared. Independent priority and mathematical review are requested. The calculations in [checks.txt](checks.txt) test identities and small examples. The large-parameter test checks exponent slack using conservative integer bounds, without generating the random graph. It does not establish a practical finite threshold.

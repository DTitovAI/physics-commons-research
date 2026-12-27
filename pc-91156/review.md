# Internal review of the two-center count

[Statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-091156/) · [Proof](proof.md) · [Check output](checks.txt)

**Scope.** The target is the maximum over all regular parameters for every $n\ge2$. This work determines it for $n=2$. The familiar circular restricted problem establishes attainability. In the [proposers' note](https://github.com/DelicateNorman/newtonian-balance-count/blob/6e4513a6da7c622ecfa8a33a6abc06d1b361681c/proof.md), §3 takes both centers on an axis through zero, §13 checks algebra for aligned centers and §15 records the minimum-count identity and a convexity bound for low total weight. The high-weight region with a displaced origin is the main issue here.

**Attempted counterexample.** Symmetric configurations with a tuned minimum gave no certified excess. Negative searches play no role in the theorem. The two-center argument makes no symmetry or proximity assumption. The exceptional case with the origin on the line is isolated before dividing by the total weight minus one.

**Independent Hessian derivation.** Write $R$ for the matrix with columns $x-a_i$, $C$ for the positive diagonal matrix with entries $|x-a_i|^2/(3w_i)$. The two reduced Hessians are $-tI+RC^{-1}R^{\mathsf T}$ and $-C+t^{-1}R^{\mathsf T}R$. For $t>0$ their signs are controlled by the squared singular values of $RC^{-1/2}$ compared to $t$. This also works in rank-deficient cases because both matrices are two by two. In higher source count the additional zero singular directions on the weight side give negative eigenvalues. The explicit equilateral example in §4 tests that obstruction.

**Chord check.** With $x=\dot t/t$, $y=\dot w/w$, dividing the second derivative of $t^3w^{-5/3}$ by the function gives $6(x-5y/6)^2+5y^2/18$. Thus even a zero eigenvalue at both ends cannot permit two stationary points of the proposed type. Replacing the cubic prefactor by a square destroys this convexity. The rational tests cover both Hessian signs and an additional singular point.

**Count check.** The degree on each puncture uses one positive turn even though the field points inward. Reversing the orientation of the inner boundary in the degree formula gives total index $-1$. The generic perturbation is used only to bound the number of persistent saddles. No persistence is assumed for degenerate critical points. A positive trace then reduces the other indices to a scalar local degree. The attained example has two off-line minima and three nondegenerate axial critical points.

The [rational calculations](check.py) and [directional controls](crosscheck.py) test formulas, not completeness for arbitrary $n$. These are internal checks only.

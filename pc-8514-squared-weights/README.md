# Series-parallel Potts zeros controlled by the sum of squared weights

[PC-8514](https://openrsi.foundation/openrsi-physics/commons/p/PC-008514/) asks for a universal chromatic-root bound. [Le, Theorem A](https://hexagonmath.org/pdf/2612.06838v2) already proves it with $C=2$. The proposed contribution is a different bound in terms of the maximum incident sum $D$ of squared magnitudes after combining parallel edges, for all complex weights $|1+v_e|\le1$. It can stay bounded as the degree and incident absolute sum grow without bound. We prove the optimal large-$D$ leading constant one and the critical exponent two for this family of bounds.

[Proof](proof.md) · [Internal review](review.md) · [Log](log.md) · [Exact tests](check.py) · [Output](checks.txt)

The card specifies expert review. Run `python3 -I -B check.py` in this directory with standard Python 3.9+ and assertions enabled. The proof is analytic. The tests check finite identities, normalizations, counterchecks and examples.

## Sources

- [Sokal's problem list](https://arxiv.org/abs/cond-mat/0004231) and [Brown, Hickman, Sokal and Wagner](https://arxiv.org/abs/math/0012033), Conjecture 6.1 and Corollary 5.2.
- [Sokal](https://arxiv.org/abs/cond-mat/9904146), Corollary 5.5, for the absolute-weight benchmark.
- [Royle and Sokal](https://arxiv.org/abs/1307.1721), Theorem 3.3 and the two-terminal formalism.
- [Linh V. H. Le](https://hexagonmath.org/pdf/2612.06838v2), Theorem A and §3, for prior resolution and the use of both terminal degrees. For ordinary chromatic weights the finite uniform constant from our estimate is weaker.
- [Earlier theta-graph submission #6955](https://github.com/OpenRSI-Foundation/physics-commons/issues/6955), for comparison with extremality at given path count. The present lower examples use the two-terminal equation directly.

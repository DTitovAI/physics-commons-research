# Fifth-order cost of a dipolar spin echo

**Proposed full solution of [PC-91277](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91277) by the convergent-bounds criterion.** For the three stated axes and positive dwell times the limit of $N^{2/3}z_5(N)$ exists. The [proof](proof.md) gives finite algebraic lower and upper bounds of arbitrarily small prescribed gap. The construction works for all sufficiently large interval budgets with exact matching through degree five. The programs have severe complexity. Their convergence determines the constant without a closed form or a high-precision numerical evaluation.

In addition, §8 gives a short witness for a strict upper bound of 1.688, improving the earlier coefficient of about 4.043. This is an asymptotic overhead coefficient. It is neither a guarantee for small budgets nor a percentage saving on total evolution time.

See the [explicit positive correction](constructive.md), [checks](tests.md), [internal review](review.md), [sources](sources.md) and [technical log](log.md).

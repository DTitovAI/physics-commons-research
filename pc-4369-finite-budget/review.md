# Scope and internal checks for PC-4369

## Question and comparison

* [Public statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4369) and [Gallego, Würflinger, Chaves, Acín and Navascués, Section IV, Open Problem 1](https://arxiv.org/pdf/1308.0477). The original equality quantifies over all copy numbers for the same behavior. Here we bound what tests at a fixed finite budget, even with a distance promise, can certify uniformly over finite alphabets.
* [Titov, #3062](https://github.com/OpenRSI-Foundation/physics-commons/issues/3062), [proof](https://github.com/DTitovAI/physics-commons-research/blob/cff1292a442a4bbcc01730b22a27619b3090fbe2/pc-4369-locality-cutoff/proof.md). We keep the preparation argument, table prior and single-coordinate query. The old sufficient increment at two coordinates was $4^{-N}/(2N)$ in the success parameter.
* [Zhang and Cui, #3280](https://github.com/OpenRSI-Foundation/physics-commons/issues/3280), [proof](https://github.com/DelicateNorman/pc-4369-feedback/blob/45f7e0283404c47f615bc596451771ec5b847501/submission/proof.md). Theorem 1 gives increment $1/[4(N-1)]$ and maximum-input TV distance $1/[16(N-1)]$ at two coordinates. The optimality statement for their mixture applies within that method. Their unlimited-copy theorem imposes a feedback condition.
* The new result varies the alphabet with the test budget. It gives supremum one in the maximum-input TV metric for each finite budget. It makes no claim about a fixed-alphabet limiting distance or distance to the quantum set. The proof uses elementary finite convex separation and the bounded-variable Hoeffding inequality. The comparison is limited to the sources examined.

## Attempts to invalidate the proof

1. Bob can use his first list index, even if two words agree. We retain all indices in the actual transcript. Only the minimum price depends on a reduced label, and the final model samples a full leaf.
2. A leaf allocation matching one-site marginals alone would fail for adaptive Alice. The convex sets require the full answer law for every joint choice of one setting per site. The computational test checks 1,024 such conditional cases in a two-site example. Demanding two settings at a single site would fail, as the control illustrates.
3. An earlier queried symbol can change which copy is opened next. The comparison in Section 6 retains pending full words and completed labels. On opening a new copy it uses fresh comparison data for the other unopened copies, independent of the first reply. In the finite test the actual payoff can exceed the revealed payoff, so discarding the error term is unsafe.
4. A union bound over index-dependent strategies could itself depend on the list length. The grid here is on terminal reward arrays only. For a fixed context and input word the revealed game maximizes over all remaining symbol strategies. This maximum is a fixed Lipschitz function of the array even for arrays chosen from the realized lists.
5. Exact locality requires nonnegative residual mass and exact marginals. Section 5 uses a separating functional on full tables. The all-failure branch is a single leaf after conditioning on seeds, and its target follows by subtraction. In Section 7 the price saving uses silence independent of the table. The price on other leaves is bounded through conditional laws without assuming the optimizer knows hidden masks.
6. The time-ordered score uses correlated choices of the two coordinate indices to average entries of the given array. It is a linear witness, with its score difference bounded by the maximum over all input tuples. This step is separate from what an ordinary Bell experiment may conclude.

## Reproducibility and limits

[check.py](check.py) uses integer logarithm bounds on (1) and (4). For $N=h=100$ and $k=2^{44}$, the logarithm of the prefactor of (4) is at most $2^{3524523}$ while $L\delta^2/2$ is at least $2^{20445973}$. The elementary union bound is strictly below one. This is an existence check on size inequalities. No such lists were enumerated. Small games use $m=q=k=2$ and two lists of three words, outside the large-parameter construction. Exact arithmetic tests the adaptive induction for 16 rewards and all indicated states, then checks the conditional table projection for a separate adaptive order.

The public card specifies expert evaluation. There is no checking program for this problem. These are internal checks. Independent review is requested in particular for the transition from (3) to (2) in the presence of arbitrary interleaving.

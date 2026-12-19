# Scope, source comparison and internal challenge tests

The claim covers the exact [PC-90400](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90400) layer averages for labelled terminal patterns of an open two-row ladder under uniform random sequential occupation. It compares neighboring averages over layers, without assuming individual patterns in one layer are equiprobable. It does not cover other widths, periodic boundaries or arbitrary deposition rates.

## Sources and advance

Xinglang Zhang and Zhiqing Cui, [proposal #3432](https://github.com/OpenRSI-Foundation/physics-commons/issues/3432), [research note](https://github.com/DelicateNorman/ladder-jamming-curvature/blob/50c1d54a8bff85803b63ee41d316a07d04c00622/proof.md). I use their sharp target, run weights, recurrence and boundary cancellation. Their finite result reaches 320, and their asymptotic argument gives eventual strictness with no usable starting length. Their bound on the limiting curvature is stronger than the limiting constant needed here. My contribution is an explicit uniform comparison, including the error after two differences, and a finite certificate meeting it with no missing length.

The following background abstract pages from the problem card were consulted: [Chern, Hwang and Tsai on random seating](https://arxiv.org/abs/1406.0614), [random sequential adsorption on a ladder](https://arxiv.org/abs/2312.02747) and [stochastic dominance on graphs](https://arxiv.org/abs/2611.14718). The proposed adjacent-triple estimate is a separate question. The proof needs no external probabilistic limit theorem.

## Internal challenges

* At zero holes a single run replaces two end runs. Treating them as identical gives a wrong generating series. In fact the constant coefficient of the correction is $1/2-4/9=1/18$. The replay checks that this term is present, and checks the full cancellation formula through degree 35 against the original series. It uses the single-run probabilities themselves for the finite test.
* The residue formula is checked on $yV$ for zero holes, zero excess run length and interior parameters. The proof covers both boundary cases algebraically. In particular $V(0)=0$ at zero excess length, making removal of the divided difference essential.
* The derivative bounds enclose full boxes. A coarser initial calculation could not certify a sign. Rewriting the interpolation to reduce interval overestimation and refining the boxes resolved this. An additional run at 96 by 48 boxes checked the same inequalities as the default 64 by 32. The proof requires only the default test.
* To test shifts, factors of two and graph conventions, the replay independently deletes closed neighborhoods of the first selected vertex and agrees with every run-formula probability up to length 8. At length five the rational graph calculation supplies equality. For larger finite lengths the strict tests use enclosing arithmetic. The final two ranges are $5\le n\le2048$ and $n-1\ge2048$.
* This is a proposed computer-assisted proof. Independent checking of the residue identity, the absolute norm bounds, the arithmetic implementation and priority is requested. No external verdict or formal verification is claimed.

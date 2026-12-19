# Scope, related work and internal attempt to falsify the result

## What is new here

[The original question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90431) concerns both signs of the error, for every fixed tolerance, using an infimum of pairwise testing divergences. [Fang, Fawzi and Fawzi](https://arxiv.org/abs/2411.04035) state the prior bound in Theorem 25 and ask about the square-root order in their discussion. [Zhang's announcement](https://yuxuanzhang1995.github.io/agentic-research/square-root-remainder-for-generalized-quantum-equipartition/) and [working paper v1](https://yuxuanzhang1995.github.io/assets/pdf/agentic/generalized-quantum-equipartition-v1.pdf) already give a proposed affirmative answer, including the one-site variational rate. The product-rate separator and the one-sided occupation argument here are adaptations of his Sections 2 and 6.1. I did not use the conclusions of his Theorem 1 or the heat-kernel transfer as assumptions. The two approaches have not been cross-certified by independent reviewers.

Here the same logarithmic score is used at all tolerances and against all alternatives. Its defect after a balanced split is bounded in **operator norm** on the whole physical space. On symmetric purifications a $k$-site term costs $O(\sqrt{k/n})$ times its norm in the coherent transform. Summing these estimates allows a loss $O(n^\alpha)$ in each of two alternative tensor comparisons for any fixed $\alpha<1/2$. A one-site span condition replaces the uniform max-divergence bound. The claim of an extension is relative to the cited statements. Priority beyond these comparisons has not been established.

## A strict example

Take the sole null $2^{-n}I$ on qubits. Use the singleton diagonal alternative with entry
$$
 2^{-n+|\sum_i x_i|^{1/3}}
$$
at the sign word $x$. It is permutation invariant, and the log ratio between a joined entry and the product of entries has magnitude at most $2(j+k)^{1/3}$ by subadditivity of the cube root. The two positive-order comparisons imply both relaxed assumptions. Exact tensor membership already fails at two sites. No scalar normalization at each size can restore it since the ratios at $(+,+)$ and $(+,-)$ differ. Thus this example lies outside the exact hypotheses. Separately, allowing all densities as alternatives illustrates that support inclusion can hold even when some individual pairs have infinite max divergence.

## What could invalidate the proof

* **Postselection.** The ordinary marginal of a null is feasible. The polar inequality bounds the probability of a joint product effect by a product of two suprema. Dividing by the actual probability of the first effect need not produce the desired conditional bound. The proof never divides this way.
* **Entangled eigenvectors.** A bound on product vectors alone does not give a dimension-free operator inequality. Score (2) uses the entire reduced trace and explicitly pays a polynomial factor. Multiplicity factors cancel only after dividing the lifted tests by the corresponding multiplicities.
* **Noncommuting alternatives.** In score (3) the comparison after twirling uses operator concavity. The input there must be invariant. At the end of the converse, only the central density, the chosen alternative and their score must commute. Replacing the projected trace estimate by a classical pointwise inequality for an arbitrary null would be unsafe.
* **Proper support inclusion.** A coherent direction typically leaves the one-site null support. Applying the separator directly there is unjustified. The normalized projection in proof Section 3 and the Lipschitz bound in score (7) are essential. Singular alternatives can be regularized in the entropy comparison by adding positive scalar identities on both sides of the order bound and taking a limit.
* **Large nodes.** The dimension ratio in the coherent estimate can be large at the root. For $k>n/2$ the separate trivial bound is used. At $\alpha=1/2$ the last geometric summation can cost another logarithm, so the extension excludes this endpoint.
* **Quantifiers.** Both directions of (1) are proved in Sections 4–5. The product-rate minimum is over the actual one-site null set. The alternative optimization remains regularized. No Gaussian coefficient is asserted.

[The program](check.py) compares complex coherent integrals evaluated by symmetric projections against direct sphere quadrature, tests compression on entangled symmetric vectors, and checks the diagonal example. These finite checks are separate from the analytic argument. Independent mathematical review of the operator defect and the spectral transfer is requested.

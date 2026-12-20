# Scope, sources and internal checks

The [proposal by Qingyun Qian, issue 3530](https://github.com/OpenRSI-Foundation/physics-commons/issues/3530) asks for a general characterization and several additional tests. It uses a classical simultaneous swap. We retain that model throughout.

## Check of the operational starting point

[Zhu, Zhao and Wang](https://arxiv.org/abs/2408.02506v2) supply the NS superchannel constraints, the one-shot program, classical swap calibration, the additive conditional-min-entropy bound and the asymptotic converse. Here is an independent reduction to Eq. (86) from their Eq. (72). One must handle coherences on the internal wires before counting permutation orbits.

Dephase the four internal classical ports of the superchannel Choi matrix. This commutes with the partial traces and identity insertions in (72), preserves positivity, and has no effect on the link with the diagonal resource Choi matrix. Average the two independent simultaneous permutations of transmitted and received letters in each direction. This leaves just equality and inequality of the letters on each wire pair. No irreducibility assertion for the original, undephased representation is needed.

For integer $m>1$ call the remaining positive blocks $E_1,E_2,E_3,E_4$ in match/match, mismatch/match, match/mismatch, mismatch/mismatch order (A to B first). Linking yields $m^2E_1=J$. To see the constraints towards B, trace out Alice's output in each block. Independence of Alice's incoming resource symbol gives $(E_1)_B=(E_3)_B$ and $(E_2)_B=(E_4)_B$. Summing over her sent symbol counts one match and $m-1$ mismatches. Thus $(E_1+(m-1)E_4)_B$ must be NS. Towards A one gets $(E_1)_A=(E_2)_A$, $(E_3)_A=(E_4)_A$ and the analogous NS condition. Both output traces of each block together now give $H/m^2$, so normalization follows by summing over both sent letters. Conversely these conditions on the blocks imply (72) by the same counts. Taking
$$
 (V,W,X)= (J,J,J)+m^2(m-1)(E_2,E_3,E_4)
$$
gives precisely (3), and the inverse change of variables preserves positivity. At $m=1$ all three matrices equal $J$ and feasibility means NS. Feasibility at any real mass extends to larger masses by adding the mass increment times $J_A\otimes\tau_B$, $\tau_A\otimes J_B$, $H\otimes\tau_A\otimes\tau_B$ respectively. This justifies rounding.

## Attempts to falsify the rate claims

* The completion of two NS marginals does not assume a joint extension with those exact marginals. The positive residuals increase both masses and introduce the displayed product terms. The factor below two is independent of dimension.
* In Section 4 an output state independent of Alice's input is forced only after postprocessing the complement. At $p=0$ invertibility fails and $g_B=1$, so a discontinuity in the exact problem is essential. The gap example has $p=1/9$. At $p=1$ the two B masses coincide. The strict gap survives a reverse bit because the fixed-marginal extension restricts to the old extension under a fixed reverse input and discarding its output.
* In the exact erasure example the A record on an erasure must retain coherence. If Alice is also dephased then the correcting operation can depend on the input even on that branch. For example at the fully classical level add half a unit of the opposite bit to each input's output law using the A marginal on the residual, giving mass $3/2$. That would invalidate the lower bound of two for that modified channel.
* A single pair of fixed channels is not the family in [Gao, Ji and Liu](https://arxiv.org/abs/2609.30762v1). Their family theorem applies because NS alternatives include a faithful replacer and tensor products. The proof uses their trace-preserving theorem, not subchannel smoothing. Even independently of that preprint, (1), the first equality of (2), and the direct examples using only max divergence remain available. For the flagged channel the elementary relative-entropy limit in Section 5 does not depend on the preprint.
* The opposite noiseless letters already follow from ZZW's benchmark. The main differences here are the fixed-marginal rate, the strict asymptotic gap, the smoothing construction and the tests of one-use substitution. The examples are analytical. The code checks their finite certificates and the orientation of the marginal equations, not asymptotic optimality by extrapolation.

No general impossibility theorem for all single-letter formulas is claimed. The discussion of prior work reflects the sources inspected, without an exhaustive priority claim. Independent review requested.

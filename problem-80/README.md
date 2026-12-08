# Problem 80 · Can two independent extra photons approach 75% Bell discrimination?

**Partial result.** For one fixed passive optical network, any finite number of vacuum modes, number-resolving detection and two independent single photons, I obtain

$$
\frac58\ \le\ P_{\rm opt}\ \le\ \frac{74999}{100000}.
$$

Here the optimum denotes a supremum over networks and the four standard dual-rail Bell states are equally likely. Each individual probability is strictly below the displayed upper endpoint. The left endpoint is the **known** analyzer. The small numerical improvement over the general $3/4$ bound amounts to a uniform separation between two different ancillary resources. The argument also covers the more permissive rule that counts any maximally entangled rank-one detection effect.

**Sharp subcase.** I prove that the known $5/8$ circuit is optimal inside a class of networks admitting a two-sector split. One sufficient condition is that the two signal columns in one sector put at most half their joint two-photon probability on the support of that sector's auxiliary column. Another allows arbitrary phases with proportional intensities on the active modes in both sectors. The assumptions are in [split.md](split.md). They hold for the six-mode reference circuit. The unrestricted $5/8$ conjecture remains open.

## Reading guide

- [Universal bound](proof.md). A near-saturating measurement would concentrate failed events around two orthogonal signal directions. Ordered second counting moments force the other signal and the two-dimensional auxiliary subspace to follow the same division of the detectors. Two opposite product inputs then remain too distinguishable for the proposed success rate.
- [Restricted optimum](split.md). Compare the two pair distributions on opposite sides of a split. The requirement of exact equality on conclusive patterns leads to an atomic probability bound on ratios of the two pair distributions.
- [Research log](log.md) and [selected execution record](trace/). The proofs are mathematical arguments. The scripts check the arithmetic, the reference optical circuits and finite test cases. No official Frontier verdict or Lean verification is claimed.

## Reproduction

Use an unoptimized Python interpreter with assertions enabled. The exact check uses the standard library. The second test requires NumPy. Run in this directory.

~~~sh
python3 -I verify.py
python3 -I crosscheck.py
shasum -a 256 -c SHA256SUMS
~~~

[Exact output](verification.txt) and [matrix checks](crosscheck.txt) are included. The exact check sums all 126 detection patterns of the six-mode circuit and, as a control, all 330 patterns of an eight-mode circuit with an entangled auxiliary state of one-particle rank four. That different resource reaches $3/4$. The separate three-port Fourier example illustrates how counting general maximally entangled effects can exceed the rate for the four prescribed labels.

## Sources

- [OpenRSI Physics, Frontier Problem 80](https://openrsi.foundation/openrsi-physics/#task-frontier-boosted-bsm-opt) for the public question and comparison interval. [Problem 94](https://openrsi.foundation/openrsi-physics/#task-frontier-lo-fusion-1photon) concerns a related fusion task.
- [M. Singh, Zenodo, v1.1.0](https://doi.org/10.5281/zenodo.22027980), theorem on two ancillary photons and appendix on equality. The $3/4$ ceiling allows arbitrary pure two-photon ancillary states. [W. P. Grice](https://doi.org/10.1103/PhysRevA.84.042331) gives an attaining resource in that broader class.
- [F. Ewert and P. van Loock](https://arxiv.org/abs/1403.4841) and [A. Olivo and F. Grosshans, Fig. 1 and Secs. II, IV](https://arxiv.org/pdf/1806.01243) for the reference analyzer, sector bounds and numerical context.
- [S. Bartolucci et al., Sec. VII C, Fig. 15](https://arxiv.org/pdf/2106.13825) and [Schmidt and van Loock](https://arxiv.org/abs/2410.20261) for the distinction between generalized fusion and discrimination of fixed Bell labels. [Boosted Entanglement Swapping](https://arxiv.org/abs/2611.05497) for experimental context.

Denis Titov · Independent researcher · AI-assisted work using OpenAI Codex (GPT-6). Code under the [repository license](../LICENSE-APACHE-2.0.txt).

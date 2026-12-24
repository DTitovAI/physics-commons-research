# PC-2579 · A postselection-free qutrit paradox in a general compatibility pattern and a sharp bound for implication chains

**Proposed full solution.** Can the stated paradox occur without discarding any starting outcome? This answers the existence question by the explicitly allowed general-pattern alternative, using the same compatible-agent inference rules. It leaves the broader classification of multivalued chordless cycles open.

Yes. A single qutrit with 45 binary records and a final three-outcome record gives contradictory assignments to a binary flag for every value of the final record once setting labels are dropped. Each starting value has probability one third. The chronological circuit does not depend on that value. Conjugating each recording interaction by the preceding coherent evolution realizes all required pair predictions, including those separated by intervening labs.

For a chain of m certainty implications from a projective event of probability p > 0 to its complement on a common state, with consecutive projectors commuting, put h = ceil(m/2). Then h > 2 and p/(1-p) is at most cos(pi/h)^h. A rotating-ray construction saturates the bound for odd m. At p = 1/3 exactly 15 links suffice and fewer cannot work within this class. The initial inference from the three-valued record to the flag is separate.

The 15-link minimum concerns a single projective path. It is not a minimum number of agents for arbitrary protocols. The labelled quantum predictions are consistent. The paradox uses the prescribed setting-independence rule. A direct tour forcing successive individual outcomes for all starting values is separately excluded in the common projective model.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The program verifies the threshold comparisons by rational bounds, checks the 48 links numerically and tests the effect of omitting the conjugations in a three-memory circuit. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-2579](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2579) · [Nurgalieva and Vilasini, Definitions 9–14 and Section 7](https://arxiv.org/pdf/2502.03874) · [Cabello et al., odd cycles](https://arxiv.org/pdf/1310.8330) · [Walleghem et al., GHZ argument](https://arxiv.org/abs/2409.05491) · [Gisin et al., bipartite games](https://arxiv.org/abs/quant-ph/0610175) · [Zambrini Cruzeiro and Cabello, perfect strategy](https://arxiv.org/abs/2611.36617)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The accompanying record is a partial selection of technical events and file snapshots with UTC times. Personal paths are excluded. Explicit redactions are marked. It is not a full session export.

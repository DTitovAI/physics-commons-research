# Research log · PC-91387

[Proposal #13624](https://github.com/OpenRSI-Foundation/physics-commons/issues/13624) · [Lee and Lami](https://arxiv.org/abs/2609.28440) · [Rødgaard](https://raw.githubusercontent.com/FSD-roedgaard/fsd-research/eae163b3d3db884fabc7e0426cba7885360cd984/papers/candidate-list-discrimination/main.tex) · [14616 proof](https://github.com/gitchw/physics-commons-contributions/blob/556d2db9de71d59dc951640127f6deb8333d5e3b/pc91387/proof.md) · [15466 proof](https://github.com/JRMark-Lab/openphysics/blob/da310a7c6fc6f444aa7b2b5a0a4073ae6592617b/PC-91387/README.md)

[Submission 14616](https://github.com/OpenRSI-Foundation/physics-commons/issues/14616) proves the sharp factor for two Gram eigenvalues and gives a scalar row argument. [Submission 15466](https://github.com/OpenRSI-Foundation/physics-commons/issues/15466) resolves pairs for common-scale projection signals. Here the Gram spectrum can have arbitrarily many distinct values, and the nonzero eigenvalues within one signal may differ. The proof uses the row argument of 14616 with a different trace test, and a separate distance argument for incomparable endpoints.

The first approach compared the root of a principal compression to the compression of the full root. A numerical search did not disprove the proposed aggregate sign, but separate resolvents failed the sign test. This approach gave no proof for all ensembles.

Use a common label projection and two matrix endpoints. For a rank-one projection, the entire compressed problem depends on the total weight of the retained labels. A joint convexity estimate on the squared distance of positive square roots gives a lower bound with the required square-root constant.

For higher rank, test against the tensor of the off-block projection and the endpoint root difference. If the endpoints are ordered, an integral of positive powers makes the scalar test work with the row lemma of submission 14616. The same test yields the equality requirements. A simultaneous decomposition of the label effects gives a second class without the endpoint order condition.

The preliminary ideas about general spectral pairs are exploratory. The proved assertions are those of §1 of the proof. The small numerical tests use actual signal matrices and independently recompute the Gram errors.

The script recomputes the PGM on 1,497 proper lists and compares errors with the Gram formula, including equality cases and incomparable endpoints. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T22:17:59Z identified the proposal. Other matches are discussed above where relevant. I found no submission in that search giving this result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection from the Codex session export and the contemporaneous research log. It includes command fragments, output excerpts, UTC times, research notes, comparisons, draft snapshots and local check inputs and results. Personal information, local paths and identifiers have been omitted. Times for the separate log have second resolution. Gaps remain and completeness for grading is not asserted. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

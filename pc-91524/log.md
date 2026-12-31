# Research log · PC-91524

[Proposal #15288](https://github.com/OpenRSI-Foundation/physics-commons/issues/15288) · [Milton](https://arxiv.org/abs/2008.03394v1) · [Bogdan, v3](https://arxiv.org/abs/2611.29402v3) · [Kern](https://arxiv.org/abs/2612.35862v1)

Bogdan's Proposition 13 gives interval geometry via support values. I use the Hill interval and lamination closure from that application. My test instead evaluates a joint strain and stress defect with fixed monomial tables. It has no effective-tensor or texture optimization as input. I found no earlier matching solution submission for this card.

Use one rotation shared by all twelve fields. Check the complementary identity, including all cross terms. Model an arbitrary finite Fourier list on a common unit cell using integer frequency maps.

Replace the orientation choice by the survival sum for the minimum of binned samples. Bound both the cap error and the rounding error before taking the outer ball moment. Recover witnesses one coordinate at a time.

In a cubic frame average three close laminate outputs. Track a product of matrix lower factors instead of assuming exact symmetry at intermediate stages. Check the reverse trace gap by projecting a harmonic fourth tensor. Treat the coupled example separately.

Adversarial checks included a split of each sign, an isotropic seed, equality at the transverse projection factor and a degenerate interval for the target shear. The interval test uses a distance to the full tensor, so its use at a Hill endpoint does not require attaining the bulk exactly before taking the limit.

The check covers the public trace benchmark, the coupled example, a rational Gram calculation on the nine-dimensional harmonic space, reduced moment tests and 1,360 full matrix lamination steps. It does not run the large hierarchy or verify its limiting arguments. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T21:33:10Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection from the Codex session export and the contemporaneous research log. It includes command fragments, output excerpts, UTC times, research notes, comparisons, draft snapshots and local check inputs and results. Personal information, local paths and identifiers have been omitted. Times for the separate log have second resolution. Gaps remain and completeness for grading is not asserted. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Reviewed the quantifiers of (1), (2) and (7) and the independent arguments of §§7–8. Replayed the exact moment and laminate tests. Restricted the claim to the finite bounds and the cubic upper endpoint.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.

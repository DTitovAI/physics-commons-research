# Technical supplement for [PC-90316, #3297](https://github.com/OpenRSI-Foundation/physics-commons/issues/3297)

Denis Titov · Independent researcher

The [pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/ea878de102dbe41062cc989062f5936cfdacf584/pc-90316-corner-spectrum/proof.md) remains the mathematical submission. The attached inputs are historical evidence. I have kept the [original trace](https://github.com/DTitovAI/physics-commons-research/blob/ea878de102dbe41062cc989062f5936cfdacf584/pc-90316-corner-spectrum/trace.jsonl) and the original files unchanged.

## Scope of the record

A complete unedited session is unavailable for release. The original task log recorded selected actions and file writes. This supplement adds 35 timestamped tool calls recovered from a separate Codex event record, with selected input and output excerpts in [events.jsonl](events.jsonl). The record includes earlier screening among multiple problems. The intervals between events do not measure active work. Private data have been excluded. The export omits unrelated work, local setup, full search returns and third-party source texts. It does not document every intermediate inference.

The UTC fields give recorded call and return times. Each excerpt is a literal substring. Multiple excerpts in a row need not be adjacent. The wrapper status describes the outer call, which can complete even when an underlying command fails. Original trace line references are one-based. The Markdown input files preserve the scientific text within the recorded tool calls, including leading or trailing line breaks. The headings and explanations below were prepared retrospectively.

## Correction of priority

I missed the [supplement by Xinglang Zhang and Zhiqing Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2902#issuecomment-7838728721) posted on 18 December 2026 at 11:15:23 UTC. My submission followed at 21:58:03 UTC. The supplement states a positive lower bound on the unscaled gap for every fixed overhead in the large-$n$ limit. This implies a stronger conclusion than my positive scaled liminf. I withdraw any priority claim for the negative answer. This corrects the comparison in my [original review notes](https://github.com/DTitovAI/physics-commons-research/blob/ea878de102dbe41062cc989062f5936cfdacf584/pc-90316-corner-spectrum/review.md). See also [their review](https://github.com/OpenRSI-Foundation/physics-commons/issues/3313) and [their later submission on the growth order](https://github.com/OpenRSI-Foundation/physics-commons/issues/3356). My proof uses their earlier cell and corner framework. The contribution I ask reviewers to assess is the alternative argument through strong convergence and the local essential spectrum.

## What survives from 18 December 2026

The problem appeared in a preliminary comparison at 21:00:40 UTC. The dedicated comparison resumed at 21:31:08 UTC. The recorded retrieval of the proposal body does not demonstrate a review of its comments. The first entry in the task-specific trace is at 21:31:55 UTC. Lines 34–36 contain two checkpoints and a search record.

The [21:44:15 UTC input](214415-part1.md) contains §§1–5 including the compactness argument. The [21:45:17 UTC input](214517-part2.md) starts with §6 and continues through the appendix. Joining the two with two line feeds reproduces the proof in line 37 of the original trace. I found no earlier written versions of the strong convergence proof or the Hardy argument in the inspected events. These fragments show when the arguments were recorded, without a continuous derivation in between.

## Mathematical checks for §§3–6

**Minimization.** In §3 the capped trace tests at opposite corners of a row become asymptotically orthogonal under the separating modulation. The finite Gram matrix has norm $1+o(1)$, so the two tests together charge that row only once. The column argument exchanges position and momentum. Together with the upper comparison this identifies the limit as a minimizer. Section 4 then excludes a common positive rank-one lower bound for adjacent effects by varying the shared part. Stationarity would force a nonzero square-integrable eigenvector of position or momentum.

**Strong convergence.** For bounded weakly null vectors escaping on a coordinate tail, the two wrong signs tend to zero by the trace estimate. The two surviving weak column limits sum to zero. If they were nonzero, their common rank-one operator, rescaled, would be dominated by both adjacent limiting effects by Cauchy–Schwarz. This contradicts §4. To reach arbitrary weakly null vectors, choose the cutoff radii slowly enough that the product of the two central cutoffs sends these vectors to zero in norm. For fixed radii the product is Hilbert–Schmidt. Apply the momentum split only to the position-central part. Taking $h_n=(A_i-F_i)f$ now gives $\|h_n\|^2\to0$.

**Index.** Section 6 applies to any four-effect measurement of finite sign cost. A gap in the essential spectrum inside $(0,1)$ would allow a spectral cut defining a projection modulo compact operators. The compact commutators, including at the crossing, make the translated loop a norm-continuous Fredholm path. On the positive side its index equals that for the Hardy projection. The Cayley multiplier acts there as an isometry with one-dimensional cokernel, hence index $-1$. On the negative side the index is zero. Index invariance excludes the gap.

## Reproduction

Use the [original trace](https://github.com/DTitovAI/physics-commons-research/blob/ea878de102dbe41062cc989062f5936cfdacf584/pc-90316-corner-spectrum/trace.jsonl) saved as trace.jsonl and run `python3 -B verify_assembly.py trace.jsonl` in this directory. The [verification script](verify_assembly.py) checks [file digests](SHA256SUMS) and the [assembly instructions](assembly.json) against line 37 of that trace. This verifies the text comparison only. The hashes cannot certify the completeness or the original dates of the event record.

I reran the finite tests and reproduced the [pinned output](https://github.com/DTitovAI/physics-commons-research/blob/ea878de102dbe41062cc989062f5936cfdacf584/pc-90316-corner-spectrum/checks.txt). These checks cover auxiliary identities. They do not verify the analytic proof.

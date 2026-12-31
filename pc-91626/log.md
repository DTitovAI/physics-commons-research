# PC-91626 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Both parts of the question. Convergence in probability through even dimensions and an exact, effectively convergent specification of the deterministic limit.

[#15711](https://github.com/OpenRSI-Foundation/physics-commons/issues/15711) (Xiaotian Li) gives a strict lower bound above the conjectured worst-case value and an upper bound from the Pauli witness. This submission proves convergence, supplies two-sided finite approximants with a stopping test, and improves the elementary lower bound from about 0.584852 to above 0.585164.

## Development

Trace moments averaged over signs lead to a matrix on reduced words whose eight color classes are isometric. Damping and truncation give an approximate polynomial parent. Checking the radius of the root column exposed a factor of two in the finite proof, corrected by using a larger optimization ball. A support estimate for powers and a length inequality control the full operator. A second compactness argument checked the limiting identification. The numerical refinement uses a cubic tangent remainder and a decomposition of six-step loops into four triangles. The ungrouped norm bound was too weak at small weights. A weighted Schur test on the two free factors suffices for the grouped terms.

## Verification and scope

The standard-library script verifies finite word and parity counts, the triangle partition, the Schur inequalities and a rational enclosure for the lower certificate. It does not solve the large approximating programs. The convergence proof and the error estimate are analytic.

The value is specified to arbitrary precision. The finite sizes grow extremely fast. The error controls the deterministic approximants, with no rate claimed in the random matrix dimension. No elementary closed form is claimed.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, exploratory calculations, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

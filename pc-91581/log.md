# PC-91581 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The regime of many checks with mixed local Pauli directions, including spectra outside the three multiplicative inequalities. A uniform bound over all admissible iid laws is obtained for a large family of codes.

[#15752](https://github.com/OpenRSI-Foundation/physics-commons/issues/15752) poses the question. [#15852](https://github.com/OpenRSI-Foundation/physics-commons/issues/15852) treats locally commuting checks. The results here allow local projections of rank two and arbitrary admissible iid noise, with a condition on the code or a small exceptional fraction of codes.

## Development

The first local comparison ran into a sign obstruction for fully mixed columns. A calculation with two generators suggested expanding a general numerator coefficient on the subgroup locally parallel to its index. Character orthogonality makes the expansion coefficients nonnegative. Truncation gives a product lower bound. An exact reciprocal identity and weighted Cauchy give an enumerator test. A first guess of two for the sum of three clipped weights was too optimistic, so the proof retains a 1/42 allowance. Tangent splits near the sphere and a separate interior estimate let a type count handle all iid laws at once.

## Verification and scope

Direct class enumeration checks the Fourier identities on all 315 rank-two spaces at length three with four noise choices each, and on six higher-rank examples. The 78-site example uses the Fourier formula and exact rational arithmetic.

The exceptional stabilizers are unresolved in general. The exponent concerns their upper fraction under the stated ensemble. The collision inequality for qualifying spaces has no asymptotic slack.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, NumPy and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, exploratory calculations, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

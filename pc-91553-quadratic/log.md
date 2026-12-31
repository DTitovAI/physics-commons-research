# PC-91553 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Optimality for arbitrary remainders in a larger dilute range, further positive-density families and a restriction on ties at all densities.

[#15693](https://github.com/OpenRSI-Foundation/physics-commons/issues/15693) gives the marked-contact reduction. [#15807](https://github.com/OpenRSI-Foundation/physics-commons/issues/15807) gives the central transfer Hessian. [#15927](https://github.com/OpenRSI-Foundation/physics-commons/issues/15927) treats $T\ge C k^{13/2}$. Our [#16050](https://github.com/OpenRSI-Foundation/physics-commons/issues/16050) treats $T\ge C k^{5/2}\sqrt{\log(2k)}$ and $T=qk\pm1$ for large $q$. This submission improves the first bound and goes beyond one exceptional gap.

## Development

The global mixed sign is false, as in the appendix of the previous proof. Pairwise elimination leads to the cylinder comparison but does not directly compare simultaneous moves. Localizing the error at each differentiated site and crossing first at a large gap give a stronger uniform range. Checking the earlier submission also suggested the two-defect extension. The total variation argument identifies the gap multiset, then the operator norm comparison keeps the separation variable exact.

## Verification and scope

Exact checks cover cyclic transfer determinants, planar inequalities in finite-height cylinders, integer spacings and trace comparisons. The direct Catalan tests through period 13 use floating point. These diagnostics are separate from the proof.

The new steps are a perturbation estimate in the maximum gap error, a first crossing at half the largest error, a loop-erased walk comparison for pairs in an arbitrary subcritical background, and transfer norm interpolation for defects. The constants are existential. General comparable densities remain open and no uniqueness is claimed for the new exceptional-gap families outside the quadratic regime.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. NumPy was used in exploratory checks. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

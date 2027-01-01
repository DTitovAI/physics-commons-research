# PC-91640 · Research log

1 January 2027, UTC. Denis Titov (DTitovAI).

## Question and prior work

Can one allow common isometric copies, a regular flat direction outside their span in each factor, and changing rank in the partner?

[#16156](https://github.com/OpenRSI-Foundation/physics-commons/issues/16156) covers, among other cases, a fixed side of support for both factors. [#16187](https://github.com/OpenRSI-Foundation/physics-commons/issues/16187) permits an arbitrary partner if the regular flat directions in one factor are all copies on one side. [#16577](https://github.com/OpenRSI-Foundation/physics-commons/issues/16577) gives amplification and reduction to smaller subspaces. Here a support test in just one factor allows noncopy flat directions in both. In the first pair in §6 the projected ternary reductions start at the full input spaces.

## Development

The obstruction is zero mixed curvature at common copies, together with a possible change in the partner kernel. Two different stack estimates handle this. Strong concavity pays for moving a full frame of first-factor copies. On the second factor, testing normalized tangent bounds on both sides of the identity controls the entire matrix of linear errors by the entropy excess. Removing the discarded directions against the moving gradients makes their first variation exactly zero. The moving-base inequality is then needed only for the final curvature comparison. Pulling back the original metric after column compression gives the more general sufficient condition. In the examples the partner is credited to Cao. The determinant computation supplies a different flat first factor, and the two tests fail on a pair of copies of the partner.

## Verification and scope

The finite diagnostics check 625 pairs of complex coefficients, 18 negative controls for compression, 576 examples with both ranks increased and 1,152 joint perturbations. They illustrate §6. The argument for general matrices and neighborhoods is analytic.

Section 6 includes a case with both ranks varying. Its second factor is the first example of Cao in §6 of #16187. The criterion is sufficient. General singular minima with common copies and no such compression bound remain open.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, NumPy, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. Earlier drafts and exploratory diagnostics are included for context. The final proof and check.py specify the claims and tests. This selection is incomplete. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.

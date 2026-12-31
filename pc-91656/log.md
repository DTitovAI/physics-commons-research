# PC-91656 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The fixed-output depth question for the uniform Clifford ensemble, with a sufficient test for individual inputs.

No previous solution submission located for this card. [#16481](https://github.com/OpenRSI-Foundation/physics-commons/issues/16481) is the proposal by Xiaotian Li. Goubault de Brugière et al. prove a worst-case 6n bound and a 5n bound up to permutation. Their Section 3.3 reports empirical depths for random instances.

## Development

Two crossing networks alone with the restricted box choices miss reversal already in small dimensions. Keeping the residual route, we selected a chart from the image of the vertical Lagrangian, so that the input shear stays random even after conditioning on the linear map. Pairing a swap with a CZ changes its cost from three to two. The mark probability is thus one quarter. Maximizing within blocks before summing over endpoints accounts for paths that have merged. The total includes the full residual depth bounded by twice the maximum flag displacement.

## Verification and scope

The check replays all 20,335 invertible binary matrices of sizes one through four, tests crossing phase bases and schedules, and computes the exact exponential moment over 53,988 distinct terminal profiles for a six-row block. The ensemble and asymptotic tail proofs are analytic.

The universal 5n question remains open. A long residual route and an expensive first network can occur on the same input. This is a bound on an explicit synthesis, with no lower bound on the optimal depth at exceptional inputs. The proof uses phase absorption in the second network from Theorem 2 of the paper below. Expert review requested. The card has no checking program.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.

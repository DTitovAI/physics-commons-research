# PC-91652 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Uniform sharp comparison and equality for orders sufficiently close to one, plus a necessary condition on minimizers for every order in the question.

No previous solution submission located for this card. [#16469](https://github.com/OpenRSI-Foundation/physics-commons/issues/16469) is the proposal by Xiaotian Li. Chen proves a positive relative bound and attainment in an enlarged class. The sharp comparison with the constant potential is left open in Remark 1.6. Lavine treats the local operator.

## Development

A uniform limit of the eigenmodes gives no relative estimate at their common zeros. A near-wall strip controls the distant negative part of the integral kernel. A negative-part test then gives an end sign with the needed strictness. Hinge variations eliminate curvature. An interval-preserving flow gives a sign contradiction for a nonzero affine slope without requiring a simple second eigenvalue. The relative compactness input for changing orders was rebuilt by rescaling and variational convergence to the local problem.

## Verification and scope

Exact rational diagnostics test 1,600 Fourier-flow identities on Gaussian monomial cross terms, 2,300 hinge and second-moment cases, the double primitive and a strip estimate. The proof is analytic. The strip test does not estimate the threshold in the order.

The value of the threshold is not quantified. The gap comparison for the rest of the interval of orders remains open. We use Chen’s existence theorem. The proof includes a moving-order compactness argument, a flow preserving the interval and a signed exterior estimate close to the walls. No assumption of an even potential is used. Expert review requested. The card has no checking program.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.

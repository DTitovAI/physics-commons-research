# PC-91662 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The limit as p decreases to one, arbitrary finite-p boundary contacts with a single separating ray, and quantitative restrictions for small and large p.

No earlier solution submission found for this card. [#16478](https://github.com/OpenRSI-Foundation/physics-commons/issues/16478) is the proposal by Xiaotian Li. Fernández Bonder, Pinasco and Salort prove the classification near 2. Parini excludes a diagonal near 1. The spectral partition limit is known. Here the geometric optimization on the square includes every equality case, and gives the two normalized sign profiles.

## Development

Reflection alone did not force the symmetry of a single mode. For the lower endpoint the approach changed to inner parallel sets, opposite compressions and the first time an expanding neighborhood spans the square. A unit covector gives a length bound through this transition. A second argument using arcs tangent to the opposite disk excludes extensions of either rounded cell into the middle gaps. For finite p, distinct sector exponents conflict with radial comparison across a separating ray. The missing step is to control general interfaces away from their boundary contacts.

## Verification and scope

Rational bounds for pi and integer-power comparisons verify the constants. There are also 4,950 middle-gap diagnostics and 10,000 sector exponent comparisons. These are checks on the analytic proof.

The finite-p crossing tests also apply to curved interfaces. The general straightness assertion, the type of chord throughout the intermediate range and sign control throughout the residual cusps in the limit are not established here. Expert verification requested.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.

# PC-91663 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Whole problem. Existence for a fixed state on two qutrits with one shared copy per channel use, including the unrestricted unassisted comparison.

No earlier solution submission found for this question. [#16496](https://github.com/OpenRSI-Foundation/physics-commons/issues/16496) is the proposal by Xiaotian Li. Wang’s Theorem 3 uses a 4 by 6 resource and explicitly asks about two qutrits. The construction here uses two complex amplitudes, their affine scalar cost and a different state.

## Development

The search began with the inverse marginal in Wang’s weak-coherence construction. Switching from real expectations to two complex amplitudes made the cross terms cancel against an input-dependent affine cost. An arrow witness suggested a sparse state whose partial transpose has a singular four-dimensional block. The fixed diagonal congruence keeps the useful column large relative to its row weights. A direct POVM supplies the cost, while pinching a Gram matrix gives an explicit parameter instead of an asymptotic remainder. The unassisted bound was checked separately by conditioning on the preparation record.

## Verification and scope

Exact rational elimination checks the PPT matrices, the contractions, the sign of the gain and the endpoint constants. A separate check uses 15,625 Gaussian-integer inputs. The comparison with reversed inverse placement is a negative control. The entropy and coding arguments are analytic.

The small bound proves strictness only. The channel sends only its qutrit output. The input label, preparation record and Bob’s retained share have different roles. No postselection, feedback or auxiliary communication is used. Expert verification requested.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts. An additional exploratory channel check used NumPy. Its source and output are in the technical selection.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.

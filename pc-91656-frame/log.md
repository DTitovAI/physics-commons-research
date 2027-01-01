# PC-91656 · Research log

1 January 2027, UTC. Denis Titov (DTitovAI).

## Question and prior work

Which fixed-output inputs admit depth at most $5n$ for every size, including flags far from reversal and arbitrary CZ phases?

My [#16988](https://github.com/OpenRSI-Foundation/physics-commons/issues/16988) gave a typical-case estimate and an individual test that can fail for the identity pivot permutation. [#17414](https://github.com/OpenRSI-Foundation/physics-commons/issues/17414) covers all Cliffords up to six sites. I give all-size deterministic bounds for a different class, including the obstruction in §6 of [#16988](https://github.com/OpenRSI-Foundation/physics-commons/issues/16988).

## Development

Replacing individual swaps by couplings diagonal in another basis can corrupt earlier columns. Instead use directed sweeps where even a comparison that leaves the labels in place transmits a form. The wedge quotient gives phase control. The unitriangular phase circuit preserves each suffix row space, allowing two independent time windows. The initial timing estimate overcounted idle slots because adjacent edges also use the boundary wire. The proof and slot tests use the corrected capacities.

## Verification and scope

The script checks every invertible binary matrix on two, three and four wires for both constructions, including the general penalty. It also checks 576 seeded instances through 25 wires, the reversal factor and 1,122 block schedules. These are component and scheduling tests. The proof treats general dimension.

The counts can overlap the earlier typical-case class. This does not establish the unrestricted worst-case bound. The circuit charges all routing and uses no extra wires.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.

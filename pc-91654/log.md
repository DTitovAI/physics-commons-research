# PC-91654 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Whole problem

No earlier solution submission located. [#16471](https://github.com/OpenRSI-Foundation/physics-commons/issues/16471) is the proposal by Xiaotian Li. Stauffer and Vavtar give the logarithmic mixing bound and prove cutoff for vanishing refresh rates. Their Remark 1.4 asks about fixed rates.

## Development

The environment can be coupled locally on an auxiliary torus. A propagation tail transfers the resulting small expected support to the large system. A comparison with a finite-time reference avoids any hypothesis on the spatial mixing of the joint invariant law. Disjoint collars let a repeated local input be tested by product affinity, with the early global accuracy as a constraint. Short final slabs leave few regions, each of which fits into one of the tested cubes. Only the spin order with common bonds is used. In the finite test, ordering the bonds themselves can reverse a spin comparison.

## Verification and scope

The program checks support composition on 13,824 ordered triples of update maps on a three-site cycle, 4,608 sandwiches after full bond refresh, a counterexample to joint monotonicity and 405 binary product comparisons. The finite tests are diagnostics. The theorem is analytic.

The proof takes Theorem 1.1 of Stauffer and Vavtar at accuracy 1/4 as input. It gets local contraction of the graphical map after bond agreement, then bounds the Hellinger error on a cube by replicating initial conditions. The window estimate is an upper bound. No optimal window is claimed. Expert review requested. There is no checking program on the card.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.

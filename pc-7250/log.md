# Technical record for PC-7250

27 December 2026 UTC. [Question and source list](https://openrsi.foundation/openrsi-physics/commons/p/PC-007250/).

## Development

I checked whether the definition imposes bounds after all embeddings and whether the radial selector actually samples the required grid. The fixed hemisphere and equation (12) permit one irrational area compression. A single cutoff for a whole block could leave many unresolved bumps. Assigning a cutoff to each bump allows a uniform bound. Repeatedly encoding each coordinate gives the stronger injection. I compared the result with the primary paper and both restatements, and searched for later results on simplicity, commutators and subleading asymptotics.

No earlier solution under this number was found in the checked Physics Commons catalogue, contribution register or open and closed submission texts. I use the fixed disk definition, radial sampling formula (12), and normal-subgroup results of Cristofaro-Gardiner, Humilière, Mak, Seyfaddini and Smith. Their twists with unbounded subleading asymptotics motivate comparing two sampling grids.

[Cristofaro-Gardiner, Humilière, Mak, Seyfaddini and Smith, §§2.2, 4 and 6](https://arxiv.org/pdf/2206.10749) · [Cristofaro-Gardiner, Question 8.6](https://arxiv.org/pdf/2510.07680#page=56) · [Symplectic Weyl Laws, §4.2.2](https://arxiv.org/abs/2512.05454)

## Checks

Exact inequalities check the first 14 bumps, then a separate test compares 7738 irrational center distances and 336 polynomial quadratures. A rational compression gives a failure control. The proof covers all grid orders analytically. See the [review](review.md), [reproduction commands](README.md) and [output](checks.txt).

## Record scope

The [selected technical events](trace.jsonl) contain public retrieval metadata, comparison results, technical notes, proof and test snapshots, commands and test outputs. Batch timestamps mark completion, and notes are dated when recorded. Some searches, commands, attempts, intermediate edits and outputs are omitted. Personal data and local environment identifiers are excluded from the selection. All times shown are UTC. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and checks. No independent expert assessment is included.

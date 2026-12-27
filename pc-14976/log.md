# Technical record for PC-14976

27 December 2026 UTC. [Question and source list](https://openrsi.foundation/openrsi-physics/commons/p/PC-014976/). The [event selection](trace.jsonl) includes retrieval metadata, progress entries, intermediate versions and test outputs. Entries use UTC. Technical notes record when they were made. Retrieval batch timestamps mark completion of a batch. Some searches, attempts, edits, commands and outputs are omitted. Personal data and local environment identifiers are excluded.

## Search and derivation

Checked the finite-codimension version of the question, the definition using a continuous parameter map and prior announcements. Tested first an equilibrium-count obstruction, then a lower-codimension version preserving the third jet and the number of equilibria.

I found no prior submission under this number in the catalogue, contribution register or open and closed issue texts examined. Kudryashov and Goncharuk already announced a nonversality example in 2020. I make no priority claim over it. Here I give a written construction with four independent scalar conditions, exactly two equilibria and testing germs staying in the constrained class.

The contribution register and the catalogue were compared with the titles and bodies of open and closed issues using a refreshed local index. The search included the two task numbers, the source paper identifiers and terms for the relevant bifurcations, versality and topology. The comparison is limited to the sources and versions examined.

[Ilyashenko, Kudryashov and Schurov, §5.2](https://arxiv.org/pdf/1506.06797#page=36) · [Kudryashov and Goncharuk, 2020 presentation, final slide](https://people.tamu.edu/~natasha_goncharuk/2020_Nov18.pdf#page=41) · [Goncharuk and Kudryashov, §5.3](https://arxiv.org/pdf/2003.01269#page=24) · [Borsuk–Ulam, MIT lecture 8](https://ocw.mit.edu/courses/18-156-projection-theory-spring-2025/mit18_156s25_lec08_1080p_transcript.pdf#page=10)

## Tests and limits

The programs enumerate 265708 nonzero ternary sign patterns, include an equal-multiplicity negative control, and check low-order resonances, support inequalities and scaling exponents. The unrestricted dimension argument is analytic.

[Commands](README.md) · [Output](checks.txt) · [Detailed checks](review.md)

The [proof](proof.md) is the mathematical argument submitted for evaluation. OpenAI Codex assisted with source research, derivation, drafting and internal checks.

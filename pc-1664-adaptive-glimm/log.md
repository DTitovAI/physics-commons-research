# Research record for PC-1664

14 December 2026 UTC. OpenAI Codex assisted with research, mathematical development, drafting and tests.

1. Read the remaining case in the public question, the Glimm–Lax class, the stability estimate for BV comparisons and the restart property. Checked how the radius and time horizon enter. A direct application at a single small time costs an inverse power of that time.
2. Instead of propagating a bound for the whole interval at once, distribute observed discrepancy back through enlarged cells at decreasing times. The time ratio absorbs a bounded overlap loss. Localize the resulting measure at the initial line. A covering argument then permits a different radius at each point.
3. Tested the distinction from common-time convergence using paired oscillations. Separated masks give an absent mode at one of two scales. On the flat parts the triangular wave also probes any bounded-variation approximation. Extended the scale recursion to prescribed slow rates and added an explicit continuity modulus.
4. Clarified the BV norm after rescaling and truncation, and the obstruction to power improvement of the variation bound. Verified 243 finite mass redistribution tests, 12 plateau tests, exact moments and seven auxiliary Lean lemmas. Repeated the final calculations in a separate run. No official checker result is claimed.

## Scope of the technical records

[actions.jsonl](actions.jsonl) contains selected timestamped Codex tool inputs and output excerpts from development. Times are UTC. Some combined searches concern the two related projects. Search response text, process identifiers and local paths are omitted. Exploratory runs include unsuccessful attempts. In the driver notation, fnd and openLines inspect papers, titles searches for references, sf writes working files, cc runs commands, put creates or appends public files, and rep edits them. Driver names refer to the original working environment. The final programs have standalone reproduction instructions in the [overview](README.md).

[trace.jsonl](trace.jsonl) is a separate selection of technical records. It contains normalized file operations with SHA-256 digests, calculations, references and tests. For write use the input text as UTF-8, for append concatenate it, and for replace apply the ordered single-occurrence substitutions. File paths are relative to the research directory. These operations reconstruct the supplied files apart from the trace itself. Entries for calculations are summaries at recording time. The two records overlap. Personal details and local identifiers have been removed from the public technical selection.

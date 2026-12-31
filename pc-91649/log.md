# PC-91649 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The exact minimum test length in low dimensions and an upper bound for arbitrary dimension and tuple size under both hypotheses in the question.

The question was proposed in [#16459](https://github.com/OpenRSI-Foundation/physics-commons/issues/16459). I found no earlier solution submission for this problem in the comparison. Shen, Fei and Ma give the lower bound $2d-1$ and upper bound $3d-3$ with these hypotheses.

## Development

Vandermonde inversion aligns the generator phases on each edge in a simple eigenbasis. That condition by itself leaves a cycle ambiguity. Varying the pencil forces an eigenvector with two independent outgoing directions unless a pair already controls the large irreducible block. This saves length in the cyclic basis. To detect the last coupling, a short word supported on the real core replaces the full spectral projector. At maximal distance the core witness has rank one. For a last plane, its characteristic polynomial supplies a corresponding test of cost two.

## Verification and scope

The standard-library check enumerates words for explicit examples in dimensions 3 through 5, checks integer moments and length costs through 64, and checks 32,767 possible layer patterns through 17. The universal bound uses the proof.

The first unresolved dimension is six, with possible values 11 and 12. The terminal-layer condition is necessary. Its realizability is open. The pair assumption in the last sufficient condition is stronger than the assumptions in the question.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

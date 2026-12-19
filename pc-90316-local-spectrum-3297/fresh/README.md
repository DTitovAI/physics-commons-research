# New derivation of Sections 3–6 for PC-90316

Prepared for [the second request in #3297](https://github.com/OpenRSI-Foundation/physics-commons/issues/3297#issuecomment-7873757075). [Zhang and Cui gave the earlier, stronger fixed-overhead answer](https://github.com/OpenRSI-Foundation/physics-commons/issues/2902#issuecomment-7838728721). This folder documents the local results and the alternative argument.

## What was given

A separate OpenAI Codex session started on 19 December 2026 at 20:14:21 UTC. Its [scientific input](input.md) gives the original §2, the finiteness and upper-comparison statements of Appendix A as assumptions, the targets and the suggestion to explore a Fredholm index of a position-dependent phase. The earlier proofs of §§3–6 were not supplied to the session. No external source was opened during that run. The session used the supplied material and standard mathematics. The method suggestion and targets matter when assessing the scope of this repeat.

## Reading the mathematics

[Derivation](derivation.md) · [Mathematical checks](checks.md) · [Outcome](outcome.md). Equation numbers are local to the new text.

* Section 3 uses compactly supported probes on intervals containing an integer number of periods. A finite-rank projection and its modulated translate together charge an edge only once in the limit.
* Section 4 introduces a positive mixture of size proportional to the square of the perturbation. A signed off-diagonal perturbation is then feasible for every phase. Its first-order cost would violate optimality if adjacent effects shared a rank-one lower bound.
* Section 5 obtains tightness of the four images of a fixed test vector using both tails of each variable. A compact product of two cutoffs gives strong convergence.
* Section 6 computes the index by a one-dimensional adjoint equation. The checks also compute both products of the compressed operator with its adjoint. The eigenvalue-count argument works with arbitrary interior intervals.

## Record and scope

The [tool stream](actions.jsonl) gives all 12 technical calls and all 12 corresponding outputs in order, from the first read through the scientific outcome. A local directory path is masked in the first tool wrapper, with an explicit redaction marker. Administrative identifiers and message envelopes are omitted. The [command log](run.jsonl) independently records the input hash, every shell command, its exit status and both output streams as recorded by [the recorder](record.py). Both streams are in UTC, including any file-comparison headers from commands run with TZ set to UTC. They document the same 12 operations. This is a technical record of a fresh derivation, separate from the historical selection for the initial submission.

The intermediate files are preserved. Operations 2–3 produced the [compactness draft](draft-compactness.md) and the [variation draft](draft-variation.md). Operations 4–7 assembled and read the [first full draft](draft-full.md). Operations 8–9 revised the argument and added [checks in draft form](draft-checks.md). Operation 10 preserved the [revised draft](draft-revised.md) and formatted the equations. Operations 11–12 checked the text and wrote the outcome. Drafts are superseded by the derivation and checks linked above.

[Record inventory](record.json) lists the run's files and their SHA-256 digests, the technical stream digest and UTC bounds. This guide, the inventory, the export of the tool stream and the [consistency check](verify.py) were prepared separately by the coordinator. Run the consistency check with Python 3.9 or later and assertions enabled. It reads the records as data without replaying any recorded command. The [whole revision manifest](../SHA256SUMS) also covers these supplementary files.

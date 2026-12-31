# PC-91655 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Whole problem

None located. [#16472](https://github.com/OpenRSI-Foundation/physics-commons/issues/16472) is the problem proposal. Roy gives the global white-noise boundary and a local-noise witness at about 0.0958663. The card gives a reproducible model at about 0.2928932.

## Development

I used Roy’s mask coordinates and kept both trusted sectors. For an intact trusted triple I reduced the conditional states to two Bloch coordinates. A trial model using single-site dephasings was improved by also dephasing sites 0 and 4 jointly. For split triples I grouped each context into central parity sectors and used the Schmidt bounds there. Tangent-plane searches supplied a trial support and multipliers. I then replaced the numerical search by a rational fixed-point certificate and compared all matrix entries directly in a separate calculation.

## Verification and scope

The certificate uses the standard library and rational arithmetic for the root enclosure, cone multipliers, two linear split certificates, and strict separation. Proof sections 1–4 justify the bounds for arbitrary devices at the two untrusted sites and the exact realization. The optional NumPy cross-check recorded in the technical selection is separate.

Computer-assisted proof. The finite certificate checks a supporting plane and a physical decomposition at the same algebraic point. The separate numerical comparison of all 16 conditional matrices is a diagnostic only.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, pypdf, NumPy and SciPy for exploration, standard-library fractions for certification and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. Exploratory estimates and failed checks are superseded by the proof and final successful run. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

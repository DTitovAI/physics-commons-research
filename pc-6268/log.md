# Technical record for PC-6268

27 December 2026 UTC. [Question and source list](https://openrsi.foundation/openrsi-physics/commons/p/PC-006268/). The [event selection](trace.jsonl) includes retrieval metadata, progress entries, intermediate versions and test outputs. Entries use UTC. Technical notes record when they were made. Retrieval batch timestamps mark completion of a batch. Some searches, attempts, edits, commands and outputs are omitted. Personal data and local environment identifiers are excluded.

## Search and derivation

Checked the conjecture after (2.17) against the prime comparison, the shift construction and the nondegenerate bad case. The time-dependent phase charts only need to exist in the two separated windows. The full rank from the prime comparison is used after forming the filtration. Examined the neighboring submissions on other Reeb questions.

I found no previous solution under this number in the checked catalogue, contribution register and open and closed issue texts. I use the finite-cover and Gysin comparisons in Çineli, Ginzburg and Gürel and the graded dimensions from Fender’s prime theorem. The proposed additional step computes the deck representation through a two-window filtration.

The contribution register and the catalogue were compared with the titles and bodies of open and closed issues using a refreshed local index. The search included the two task numbers, the source paper identifiers and terms for the wall estimates, vortex transport, transverse maps and Floer groups. The comparison is limited to the sources and versions examined.

[Çineli, Ginzburg and Gürel, §2.4, especially after (2.17)](https://arxiv.org/pdf/2410.13093#page=21) · [Fender, prime comparison and local model](https://arxiv.org/abs/2010.01438) · [Çineli and Ginzburg, Floer time shift and orientations](https://arxiv.org/pdf/1902.06369#page=12)

## Tests and limits

An exact periodic shear tests the symplectic form and moving coordinate identity in 4080 cases. A second program tests 224 signed cyclic blocks, including negative return signs, and graded cancellation for orders 1 to 40. The Floer argument is analytic and algebraic.

[Commands](README.md) · [Output](checks.txt) · [Detailed checks](review.md)

The [proof](proof.md) is the mathematical argument submitted for evaluation. OpenAI Codex assisted with source research, derivation, drafting and internal checks.

## Revision · 1 January 2027 UTC

[Review #16917](https://github.com/OpenRSI-Foundation/physics-commons/issues/16917). I withdraw the original loop-distance inference in §5. A small $L^2$ distance does not give pointwise containment. The proposed replacement uses a closed space-time shell, translates a hitting point to $s=0$, and rules out zero-energy escape by rescaling and interior compactness in a larger tube. It treats the outer shell at zero phase perturbation and the two inner shells at fixed positive perturbation separately.

The revision also gives the cap rotation and gluing convention, the short-shift continuation, and the chain action with its iterate and action-error budget. I use unrestricted regular data for the total complex and compare each subquotient by local continuation with split data. This avoids needing a globally regular extension fixed on both split neighborhoods. Section 4 checks the actions, the frame homotopy for nearby loops and the base operator. Section 5 applies the shifted-continuation composition and its filtered contraction.

The original technical selection covers the earlier version. This entry describes the revision. The model checks are separate from expert verification of the proof.

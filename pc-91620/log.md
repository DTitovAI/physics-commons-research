# PC-91620 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

The intermediate eccentricities on the residual shape set, with reflection-breaking perturbations included.

[#15877](https://github.com/OpenRSI-Foundation/physics-commons/issues/15877) is the proposal. [#16105](https://github.com/OpenRSI-Foundation/physics-commons/issues/16105) gives explicit mass bands. [#16159](https://github.com/OpenRSI-Foundation/physics-commons/issues/16159) covers the complement of an exceptional set for every eccentricity above 7/8 and encloses that set in the region D in §1. The present calculation covers D from 7/8 through 2047/2049. It uses the shape chart and quotient in the latter proof.

## Development

Exploratory integrations suggested that a single trace and even two traces could suffer cancellation. Reversibility gives two more tests using the four blocks of the half-period matrix. The change to two rational charts removes trigonometric ranges. A residual estimate controls each propagation step in a weighted norm. The first compact cover reached d = 1/256. Two successive polynomial column operations reduced determinant enclosure loss and the final range reaches d = 1/2048. Any smaller-d extension needs separate control.

## Verification and scope

The driver compiles [kite.cpp](kite.cpp), checks rational coverage, rejects four malformed transcripts, and runs 36 layers with 51 initial boxes each. The internal run used 2,392 integration trials with 2,114 certified leaves and no unresolved box. The proofs of reduction, the error budget and the four tests are in proof.md.

The earlier complementary certificates were not re-run here. The possible remaining interval on the exceptional set is $2047/2049<e\le e_H$ with the threshold from Hu and Wu. No overlap with the near-collision theorem is assumed. The new certificate assumes strict IEEE binary64 as detailed in §5. Expert review requested.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 with the standard library, pypdf for reading papers, web search and Git. Sources compared using the public catalogue and submission titles and texts. Exploratory calculations used NumPy and SciPy. The certificate uses a strict binary64 C++17 implementation.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. The proof and final successful run take precedence over earlier versions. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal. Reproduction command in this directory is `python3 -IB check.py`. See [output](check.txt) for the exact counts. Statements imported from the cited literature are used as inputs after checking their scope. Their full proofs were not independently reproduced.

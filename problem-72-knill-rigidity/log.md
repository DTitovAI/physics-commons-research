# Development and checks

[actions.jsonl](actions.jsonl) is a selected technical record. Its UTC entries contain public lookup metadata, literature comparisons, exploratory programs and their numerical or symbolic outputs, corrections, file edits and final checks. The timestamps mark the recorded actions, including subsequent summaries of searches. Local path details are omitted. This is not a full session export. [replay.py](replay.py) only replays the file edits in memory.

1. Checked the current catalog and scope. The underlying optimization already has a reported verified proof. Selected equality and loss as the target. Evaluated the Knill matrix and compared the active block, exchange and inverse matrices.
2. Used the annihilator of the helper outputs to separate the mixed and pure cases. The zero-permanent case required its own rank and determinant bound. A plain singular-value bound in the remaining problem lost sharpness. In the fixed-block experiment the relevant normalized matrix had largest singular value about 1.115 and spectral radius one.
3. Derived a unitary condition on the two detector rows from row Grams. Wrote the remaining equation as a linear map on symmetric matrices. Factored its determinant in the three branches. The scalar component of the real rotation branch vanished at the same parameter as the plane determinant, leaving a family.
4. An early trial used the transposed rotation with an inconsistent off-diagonal sign. Direct substitution gave a large residual in the two-photon equation despite the unitary and one-photon checks. Corrected the rotation in the manuscript. The exact extraction now checks all outputs throughout the parameter circle.
5. Linearized the active equations, fitted dual multipliers on the unitary tangent space and checked the resulting identities on every complex coordinate with Laurent polynomials. Located a rank-two direction giving the least slope. Verified a full-rank constraint derivative, gave an explicit square-root construction and evaluated it independently with four-photon permutation sums.
6. For the arbitrary-loss exclusion, a trace bound forced the canonical helper block under the two stated alternatives. Squaring a map commuting with conjugate adjugation used its eigenvalues instead of its larger singular norm. The exact matrix was checked in the final version of the gate script.
7. Compared the submission list, earlier work and source scope. The [reproduction commands](README.md) cover rational identities, exact coefficient identities, a high-precision diagnostic and reconstruction of this file set. No external acceptance is asserted.


## Correction following review #1135

The first 57 records reproduce the [original material](https://github.com/DTitovAI/physics-commons-research/tree/29cb83ffce10f02c44713af9054129e1f70c6489/problem-72-knill-rigidity). Later entries record selected technical steps in this revision, including file changes and program outputs. The publication history is preserved.

* Checked the sign after (12) against [the request](https://github.com/OpenRSI-Foundation/physics-commons/issues/1131#issuecomment-7743678139). The old comparison fails even for equal moduli. Applied the estimate in [Zhang and Cui's review](https://github.com/OpenRSI-Foundation/physics-commons/issues/1135). The squared separation between the required lower bound and the new upper bound on $2|uv|$ is $8/3-9/4=5/12$. At $d^2=p_*$ the factor being cancelled would vanish, so the proof returns to (12).
* Used (2) at two different inputs to exclude an exchange of the two bypass rows explicitly. This step does not require unitarity.
* Checked the repaired identities in [trace_bound.py](trace_bound.py) and compared the three original program outputs byte for byte. These checks supplement the written proof.

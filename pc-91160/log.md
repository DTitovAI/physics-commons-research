# Research log · PC-91160

[Proposal #10337](https://github.com/OpenRSI-Foundation/physics-commons/issues/10337) · [Ma #12444](https://github.com/OpenRSI-Foundation/physics-commons/issues/12444) · [Xie #15398](https://github.com/OpenRSI-Foundation/physics-commons/issues/15398) · [Earlier moment method #15537](https://github.com/OpenRSI-Foundation/physics-commons/issues/15537) · [Kern and Milton](https://arxiv.org/abs/2509.19513v1) · [Zhang and Cui](https://github.com/DelicateNorman/isotropic-hall-inversion/blob/dffec65f48e4e89f1589e9b866a7abe9578bee49/proof.pdf) · [Taylor v3](https://raw.githubusercontent.com/DTaylor2027/weak-field-hall-bounds/67c019bb541e05cb58a2c1f9dcd9abf0510c8cbd/Hall_V3.pdf)

Zhang and Cui give the obstruction at 25 and the isotropization argument. Ma reached 35.1142. Xie lowered the sufficient contrast to 33.533 using two rotating sequences. I refine that tree for the numerical comparison. The series uses a separate argument over all geometries.

I compared the proposal, the two earlier sufficient contrasts and a related fixed-response question (#15310). The key difficulty is the universal exclusion for arbitrary indicators. I use the trace-preserving isotropization of the prior work.

Starting with the architecture and parameter data from Xie, I split pairs while retaining their total ingredient weights and reoptimized. The preliminary block implementation transposed the wrong factor and failed the published control. After correction the numerical crossings progressed from about 33.53250 to 33.52873, 33.52777 and 33.52752. I froze rational data and used a separate full matrix check.

The analytic approach came from combining compatible fields with a free scalar multiplying the target. A fixed growing penalty could have required an unproved tail rate. The scalar plus a quadratic cost removes that dependence. Pointwise phase selection, polynomial integration and amplification give rational coefficients. I checked both the small-volume witness direction and the obstruction for an arbitrary fixed cell. The probability argument in §4 is shared with the PC-90172 study.

The local script checks both signs, normal flux continuity, phase fraction and elementary binomial moments. It propagates the full loading matrices to the leaves. A separate exploratory block calculation agreed. The all-geometry argument and the infinite series require mathematical review. Run `python3 -IB check.py` from this directory. The final run output is in [check.txt](check.txt).

A search of catalogue records and issue titles and bodies for the identifier, proposal and related terminology through 2026-12-30T21:56:27Z identified the proposal. Other matches are discussed above where relevant. I found no matching submission giving the same result. This is a bounded search. Sources for comparison are listed in the submission.

OpenAI Codex assisted with the derivation and checks. [Trace](trace.jsonl) is a partial, redacted technical selection from the Codex session export and the contemporaneous research log. It includes command fragments, output excerpts, UTC times, research notes, comparisons, draft snapshots and local check inputs and results. Personal information, local paths and identifiers have been omitted. Times for the separate log have second resolution. Gaps remain and completeness for grading is not asserted. Proof drafts can precede corrections. Use [proof.md](proof.md) for the final argument.

## Revision to the original submission

Rechecked Taylor v3, the two signs in §7, the difference from 33.533 and the scale of the cutoff in (4). The series controls only the upper side at finite order.

The earlier entries and trace.jsonl document the original work, including any superseded drafts. The trace is a selected technical record. It does not include this revision. The current claims are in proof.md. OpenAI Codex assisted with this revision.

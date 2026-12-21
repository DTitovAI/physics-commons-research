# Technical summary · PC-1416

21 December 2026 · UTC · OpenAI Codex · internal derivation and checks

* Compared the catalog with issue 358 and its pinned proof. Replaced a single mobile clock by shuffles of two ordered lists of particles. The first plan to read the outermost particle failed to ensure that the output had arrived. Followed the last logical wire after its shifts instead.
* Derived an operator comparison at each cut by a two-dimensional positivity test. Optimizing the comparison determinant gives r=4 at the example parameters, including coherent hopping. Verified the boundary floor separately. The time lower example uses a forward-only generator.
* Checked all 60 directed exchanges with three particles of each type and tested 500 programmed steps. Integrated a small coherent density matrix at two step sizes. Failure probability at time 5 was about 0.06733 against an upper bound of 0.40047.
* Derived the fixed bond formula for each addressed gate. Checked 1,794 programs and two phase-error examples saturating the first and second order accumulation scales. An independent centered calibration requires a new draw for each run.
* Final command from the material directory was python3 -I -B check.py. See [output](checks.txt) for the finite experiments.

The [technical record](trace.jsonl) contains selected UTC events, reference receipts, mathematical statements, drafts, verification code and output. Each timestamp records the event or snapshot, not the start of the associated calculation. It omits earlier sessions, some searches, intermediate calculations, edits and other unselected actions. This is a partial technical record. The controlling version is [submission/proof.md](submission/proof.md).

The [comparison](review.md) distinguishes the new statements from earlier submissions. No exhaustive search, formal certification, independent referee verdict or experiment is claimed.

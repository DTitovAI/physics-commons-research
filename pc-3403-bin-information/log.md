# Technical summary · PC-3403

21 December 2026 · UTC · OpenAI Codex · internal derivation and checks

* Start from the distinction between a held command and arbitrary interpolation in #511. Check the detector, actuator, target and time-dependence quantifiers against the public statement and earlier work.
* An actuated measured bit could probe the signal inside a bin. Separate the QND bit from the controlled bit and rotate the two observed outputs before integration. Condition the unnormalized filter on Gaussian increments. Test a maximally mixed product against any command.
* A naive copy can disturb correlated states already on target. Gate the reset by disagreement and bound posterior uncertainty by Gaussian affinity. Compare the error convolution with the best binary decision and with the no-reset probability. Check a chirp and a globally Lipschitz practical law.
* Integrate the posterior over the informative normal coordinate, check correlated starting states, numerical bin averages, dephasing and a chirp integral.

The [technical record](trace.jsonl) contains selected UTC events, reference receipts, mathematical statements, drafts, verification code and output. Each timestamp records the event or snapshot, not the start of the associated calculation. It omits earlier sessions, some searches, intermediate calculations, edits and other unselected actions. This is a partial technical record. The controlling version is [submission/proof.md](submission/proof.md).

The [comparison](review.md) distinguishes the new statements from earlier submissions. No exhaustive search, formal certification, independent referee verdict or experiment is claimed.

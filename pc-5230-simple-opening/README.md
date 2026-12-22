# PC-5230 · A simple open spectrum with vanishing displaced fraction

The determinant on the ring winds, yet at every fixed positive displacement threshold the fraction of open right eigenstates above that threshold tends to zero. The same finite list of translation-invariant spinless fermion terms works for both parities and all sufficiently large sizes. The list is specified by local word tables and an existence choice of eight generic real constants.

* [Main proof and local terms](proof.md)
* [First auxiliary proof](paths.md) establishes simple generic exterior-power sums for a path with two hopping ranges.
* [Second auxiliary proof](labels.md) distinguishes the ordered sectors by their traces.
* [Scope, prior work, internal tests and limitations](review.md)
* [Finite tests](check.py), [exact arithmetic tests](exact.py) and [recorded outputs](checks.txt)
* [Five auxiliary Lean lemmas](Bounds.lean), [compilation record](lean-report.txt) and [registered checker result](checker.json)
* [Work log](log.md), [selected technical record](trace.jsonl) and [file checksums](SHA256SUMS)

This is a written counterexample submitted for mathematical review. The complete theorem has no Lean formalization in these materials. The registered checker reports a missing Solution.lean and gives no score. The supporting numerical, combinatorial and Lean checks alone do not prove the infinite-size result.

The technical record contains UTC development notes, selected searches and source checks, file snapshots and execution results. Times refer to recording or completion of the corresponding events. Some searches, intermediate changes and tool outputs are omitted. Earlier trials are retained to distinguish proposed steps from the final argument. Use the final files above for the claims.

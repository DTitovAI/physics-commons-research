# Technical record

All times in UTC on 2026-12-29. [Selected technical events](trace.jsonl) include exploratory code and outputs, selected source checks, intermediate versions, proof snapshots and the final verification runs. This is a partial technical selection. Some commands, attempts, intermediate outputs, draft changes and search steps are omitted. Personal information and local installation paths are excluded. Exploratory programs are included as records of development only. For verification use the final files linked below.

* 15:48–15:53. Started from the obstruction to the previous area comparison at $(12,12,100000)$. Tested a chord estimate, angular support bounds, weights depending on the number of sides and potential constraints for alternative triples. Explored profiles with both small and large orders.
* 15:54–16:00. Developed the common directional derivative estimate, separated large-order groups and compared the catalogue, contribution index and related submission texts. A first trial of the main order subdivision gave 1,362 boxes.
* 16:02–16:05. Tested the release candidates. A preliminary run stopped on an undecided unit-slope enclosure in a wide box. The final code requires subdivision in that case. Repeated all four evaluations after this change. The main and alternate runs finished by 16:05:37. The exact run records give start and finish times, script hashes and outputs.
* The written proof and checking notes were then completed. [Proof](proof.md), [certificate](certificate.md), [internal challenge](review.md).

## Reproduction

* [check.py](check.py) with [intervals.py](intervals.py), Python 3.9. Primary interval certificate, 1,362 successful order boxes with unbounded tails. [Recorded output](checks.txt).
* [stress.py](stress.py), Python 3.9. The same coverage on 1,339 boxes. Negative control and 80,970 unaligned-angle samples passed.
* [crosscheck.py](crosscheck.py), Python 3.12, python-flint 0.9.0. Arb evaluation of 267 profiles, 8,658 non-target triples, 1,517 requiring the joint test among the sampled choices.
* [limit.py](limit.py), Python 3.9. A deficit greater than 0.001 for the local triangle test, 7,907 intervals.

These are internal verifications. The relative importance of the pair charge depends on the trial weights. The limitation test rules out one approach to the triangle family. No counterexample to solidity is asserted.

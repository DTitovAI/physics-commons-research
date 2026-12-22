# A lower noise interval for an obstruction to Strange-state distillation

For every finite stabilizer tree with at most three one-qutrit inputs per node, arbitrary branchwise postselection and one quantum output per node, input noise at least 9/25 forces output Strange fidelity at most 19/25. This moves a necessary basin endpoint from 3/8 to 9/25. The earlier 3/4 fidelity cap remains stronger on the shared input interval. No claim about arbitrary block codes.

Read [the proof](proof.md) and [scope and sources](review.md). Run these commands in this directory with Python 3.9 or later. No installation is needed for the certificate.

    python3 -B three.py
    python3 -B origin.py
    python3 -B stress.py

The first command verifies both [binary](cone.json) and [ternary](ternary.json) identities. The second recovers the parents of the eight added orbits. The last checks the invertible-block reduction and two negative controls. [Expected counts](combined.txt), [parents](origin.txt), [controls](stress.txt).

The [official checking program](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-qutrit-strange-distill) takes a protocol, so it cannot check this no-go theorem. For calibration only, the [input](submission/protocol.json) is a fresh reconstruction of the known 11-qutrit Golay example using the cyclic complement of the nonzero quadratic residues modulo 11. Take five shifts starting at zero for both CSS sectors. The [official output](check_output.txt) on that control is L2, 30. With the authorized package run python3 -I check.py /absolute/path/to/submission from its task directory. No new protocol is submitted as a record.

[Work log](log.md) · [Selected technical snapshots](trace.jsonl) · [File digests](SHA256SUMS)

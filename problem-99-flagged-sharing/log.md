# Work log · 11 December 2026

- Read the public task, the original pair in §§6–7 and the trace-preserving switch in §8. Compared the previous OpenPhysics-Bench/Soga ten-receiver obstruction. The differently normalized channels have different output flags, so their extension counts must be tracked individually.
- Derived the joint channel restricted to one successful receiver and the expectation bound when as many as nine may succeed. The one-step construction failed already at two receivers for either separate map. Composing them before taking the effect gave 38 in the forward order and 3 in reverse.
- Rebuilt the two effects independently from matrix units and checked the characteristic coefficients. To export the actual pair with real rational entries, rotated pairs of the off-diagonal symmetric basis vectors. Read the exported Choi matrices back and tested their composed effects.
- Ran the authorized Problem 99 participant checker on the dimension-eleven pair without an incompatibility witness. It accepted the channel constraints, L0, 0 points. The upper bound of 349 uses the written kernel argument. The sharp unrestricted maximum and the general two-receiver question remain open.
- The original authors' public verification file was consulted while transcribing equation (7.1). The later issue 462 and a December key-capacity paper were consulted for comparison. This work is presented for post-freeze mathematical review. The four source matrices and the original nonseparability and kernel conclusions are credited in the proof.

[Replay transcript](trace/verification.jsonl) · [Public source records](trace/sources.jsonl) · [Redacted research tool events](trace/activity.jsonl)

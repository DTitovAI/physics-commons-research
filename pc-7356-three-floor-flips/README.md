# Connectivity and a flip bound in height three

[Physics Commons PC-7356](https://openrsi.foundation/openrsi-physics/commons/p/PC-007356/) asks whether every tileable rectangular box of height three has a connected flip graph. Our proposed answer is yes. Both base lengths must be even, and the graph has diameter at most $12(LM/4)^2$.

[Proof](proof.md) · [Internal review](review.md) · [Technical log](log.md) · [Finite checks](check.py) · [Output](checks.txt)

Run `python3 -I -B check.py` here with standard Python 3.9+ and assertions enabled. The script constructs flip graphs independently of the general proof and tests the offset in its height argument. The problem specifies mathematical review. The calculations are internal.

[Alencar, Saldanha and Vieira](https://arxiv.org/abs/2407.08684) give the two-floor reduction and a special box result in §6, and ask the height-three question in §8. [Submission 7176](https://github.com/OpenRSI-Foundation/physics-commons/issues/7176) concerns twist parity in PC-7355. We compared the issue statement only. No twist assertion is needed here.

Codex assisted in research, proof development and testing. The [selected technical records](trace.jsonl) omit some commands and intermediate work. Text and data are licensed under CC BY 4.0 and code under Apache-2.0.

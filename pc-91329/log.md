# Technical work log

First read the catalogue, the two symmetry seeds, the earlier proof and the proposed matrix test. The five-setting argument leaves the six-row case with distinct local directions. On the shared normal the two cyclic products are sextics, so one can kill an entire orbit. This gives a pair, but at a zero product the usual log derivative is unavailable.

The second step used a nonzero real ratio and split the six real differential equations into cyclic modes. Multiplying the weighted logarithmic derivatives by their denominators gives quartics. Rank loss on every real fibre would force a degree-two symmetry or a constant quotient. We require the explicit nonproportionality test because the constant case is not excluded by the argument.

Ran `python3 -IB check.py` and `python3 -IB stress.py`. The two ordinary determinants were -1 and 1. The phase-column minor on the separate example was 220269568/1953125. Also ran the proposal script on the example and the changed-axis control as described in [tests](tests.md).

The [technical record](trace.jsonl) includes dated notes, public retrieval metadata, proof drafts and tool records with verification inputs and outputs, all in UTC. It is selective. Some searches, experiments, edits, tool calls and outputs are omitted. Personal details have been removed where needed. There is no claim of a complete discovery transcript. See [tests](tests.md) for the reproducible checks.

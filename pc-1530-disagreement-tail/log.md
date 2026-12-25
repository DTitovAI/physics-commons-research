# Technical work log · PC-1530

All dates below are 2026-12-25 UTC. See the event selection in trace.jsonl for recorded times, inputs, outputs and document states.

* 17:06. Compared the tail question with qualitative finiteness. Set the target as an upper and a lower bound of exponential order for every fixed positive refresh probability. The obstruction to a direct path argument was that every edge of the disagreement was selected by two global optima.
* 17:06–17:12. Replace the entire endpoint neighbourhood in just the colour occupying an edge. Rejected treating the costs conditional on the traversal as independent. Instead dominate the edited law for each deterministic choice first, then bound the number of choices per output. A vertex-cost cutoff does not control every step. Count the exceptional sites over all candidate simple paths. Force a straight alternating segment in a separate lower-bound event.
* Compared the problem page and [Krishnan and Ray](https://arxiv.org/abs/2406.13089), including Definition 3.1, Theorems 1.1 and 1.3, and Question 7.2. Checked open and closed issue titles and bodies and contribution records. No preceding solution for this number was identified. The previous periodic-limit work is linked in the proof.
* 17:13. Wrote the bound with explicit constants. A command-format error interrupted the initial file write. The proof text was recovered from the original technical input and saved. Tested the edit at every eligible traversed edge of the finite examples.
* Internal command reproduced from this folder with Python 3.9 or later: python3 -I -B check.py. There were 4,280 prefix checks on the chorded cycle and 1,636 on odd tori. Of the total, 928 concerned cycle traversals. Also tested the measure comparison with rational refresh probabilities down to one in a billion.
* Reviewed repeated vertices, orientation of the deleted edge, selection bias, the diagonal component of the noise and the measurability needed in passing to the limit.

The record is a selection of original technical operations, scientific notes and file states. It omits some searches, commands, edits and intermediate output. Local paths are excluded or redacted. The mathematical argument is in proof.md.

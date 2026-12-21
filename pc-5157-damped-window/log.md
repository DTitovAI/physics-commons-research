# PC-5157 · Technical log

21 December 2026 UTC. Timestamps in the [selected technical record](trace.jsonl) date the saved events. A checkpoint dates the recorded statement. It need not date all calculations underlying it.

* Compared the stated problem with the local interpolation and signed tree estimate from #268.
* Used simultaneous one-site differences on all subsets. Retained the error in the empty component and summed the forcing with a continuously varying weight.
* Checked the lower bound against nonprincipal logarithm branches by using a fixed sampled time and computing the eight nonzero simple real eigenvalues of the average.
* Reconstructed the jump matrices, checked the sign and compared with the independent population-path calculation. Reviewed the conditions under which the second-order truncation remains positive.

The record covers selected source retrievals, mathematical checkpoints, technical snapshots and reproduction output. It omits earlier sessions, unselected exploration, searches, intermediate edits and other tool activity. This is not a complete export. See the [scope and failure tests](review.md) for limitations.

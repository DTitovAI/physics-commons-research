# PC-90431 · Work log for 2026-12-19

* 19:43 UTC. Compared the problem with Fang, Fawzi and Fawzi, Assumption 24 and Theorem 25, and checked the open and closed submission titles and bodies.
* 19:48–19:52 UTC. An attempt to condition on one observed block did not follow from the polar assumptions. Used a bounded affine positive test instead. Compared equal blocks by swapping paired pieces at each size. The resulting first draft gave a bound of order sqrt(n log n). It is superseded.
* 19:57 UTC. Found and read Yuxuan Zhang's working paper of December 16 in a priority search for the square-root remainder. It gives the claimed original order. Used its supporting observable and occupation-law approach. For the block expansion, resolution of the identity on the remaining n-k sites gives a norm control of order sqrt(k/n) per local operator.
* 19:58–19:59 UTC. Replaced the affirmative argument by a proof for imperfect tensor comparisons. Checked nested supports by projection, derived the defect bound and summed the level norms. Used separated spectral projections to remove the auxiliary system.
* The numerical check below compares coherent moments with independent quadrature in 22 cases, checks four compression identities and 361 splits in the relaxed example. See the scope review for the internal attempt to falsify the proof.

Run `python3 -B check.py`. The [output](checks.txt) is a finite diagnostic. This question calls for mathematical verification. There is no official checking program. [The technical selection](trace.jsonl) contains dated research actions, source metadata, file changes and tests with their outputs. It is partial and omits some searches, drafts, intermediate actions and output. Earlier versions in the record are superseded by the linked final files.

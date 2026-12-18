# Development notes for PC-13823

* Compare the proposed spectral simulation in arXiv:1907.08224 with the branch reversal in arXiv:2611.05046. Avoid an assumption that a single direction of control works at every branch.
* Consider updating a product eigenbasis at each step. Degeneracy and the lack of an efficient construction for all conditional subspaces prevent this from being a general algorithm. Use the ordered local history instead, a structural analogy with PC-12567. Retain the complex amplitude and the closing transition.
* Comparing sequential squared-overlap proposals with absolute path weights suggests sampling the whole closed word by a two-state recurrence. Two transfer matrices can be handled in Frobenius norm. For finite precision use upper envelopes and divide by the actual rational proposal probability.
* Examine the sign problem with the switches of a cancelled pair. Separability persists but the second moment grows exponentially. Derive a bound on the omitted part by stopping before a costly elimination. Construct a repeated bipartite switch circuit with complementary controls in the two branches.
* Check both directions of control, a nonzero complex trace, exact path lists evaluated numerically, the stopping rule and a separate direct calculation on small circuits. Verify the scalar relations in Lean. Submit only a restricted theorem.

[Selected technical events](trace.jsonl) include search queries, source metadata, technical checkpoints, saved file versions and test results in UTC. Grouped checkpoints use their recording times. The log is selective. Local paths are masked where present. Full correctness and novelty require independent review.

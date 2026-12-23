# PC-90635 · A circuit-level union-find threshold of at least 10^-8 for a specified rotated-patch schedule

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090635/) · [Proof](proof.md) · [Internal review](review.md)

Milestone 1 in full, under the explicit alternative-extraction-circuit clause. Serial X and Z blocks with joint terminal Z stabilizer and data readout as specified in Section 1. The joint measurement uses noisy data bits. No claim for the exact S1 schedule or for the 10^-6 milestone.

I obtain p_th ≥ 10^-8. The decoded logical Z flip probability is bounded by O(d³) exp(−c d^(1/4)) for a constant c > 0, uniformly over circuit-level local stochastic Pauli noise of rate at most 10^-8. A group of at most M errors retires after at most 2M half-steps. Shortcuts through its stationary clusters cost at most a factor of two per stage between surviving error supports.

The decoder runs unchanged. The proof collapses individually archived clusters only in an auxiliary metric, charges growth to error-chain cuts, and counts trees of distinct faulty locations without multiplying by the number of possible Pauli choices. The rooted-tree summation also appears in my parallel PC-90645 work. The retirement lemma, circuit analysis and dyadic tail here are separate.

[Proposal #5040](https://github.com/OpenRSI-Foundation/physics-commons/issues/5040) by Yue Ma. I found no earlier Commons solution under this number. The comparison in the question is the 6.6 × 10^-26 bound of Yoshida, Lake and Yamasaki for their circuit. I use their local stochastic experiment and decoder with a different specified circuit.

[Yoshida, Lake and Yamasaki](https://arxiv.org/abs/2602.20238) · [Delfosse and Nickerson](https://arxiv.org/abs/1709.06218) · [Chan and Benjamin](https://arxiv.org/abs/2305.18534) · [Fowler](https://arxiv.org/abs/1206.0800)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The supplied script checks the threshold arithmetic, propagates all single-location component subsets for d = 3, 5, 7, 9 and tests 512 small-graph error sets plus four path examples including reabsorption.

The small cases probe the comparisons in the argument. The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI

# PC-90640 · No infinite random-interchange loops on the cubic lattice up to 1.011 times the bond threshold

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-090640/) · [Proof](proof.md) · [Internal review](review.md)

The partial milestone ε ≥ 0.01 for unweighted crosses in three dimensions, uniformly over finite exhaustions. The main ε = 0.05 target and the further milestones remain open in this work.

For every β with 1 − exp(−β) ≤ 1.011 p_c the probability of a loop from the origin reaching distance R tends to zero uniformly over finite subgraphs containing the origin. This gives a relative margin 0.011 compared with the order 0.00003 quoted in the proposal. Its reading of the earlier constant is not used in the proof.

Sample independent positive Poisson clocks even on vacant bonds. Only occupied bonds execute swaps. Observe retained bonds after a short-pair cancellation test. Their likelihoods give local factors. Inserting a fixed list of marks bounds changes of the normalizing integral by induction under restricted time domains. This gives uniform conditional deletion above 0.011 in the relevant parameter range, without using monotonicity of loop percolation.

[Proposal #5081](https://github.com/OpenRSI-Foundation/physics-commons/issues/5081) by Yue Ma. I found no earlier Commons solution under this number. The argument uses the blocking-pair mechanism of Mühlbacher and Betz, Klippel and Kraft.

[Mühlbacher](https://arxiv.org/abs/1908.10213) · [Betz, Klippel and Kraft](https://arxiv.org/abs/2408.00648) · [Barp et al.](https://arxiv.org/abs/1505.00983) · [Kesten](https://sites.math.northwestern.edu/~auffing/papers/K12.pdf)

## Reproduction

Run in this directory using Python 3 and its standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script verifies the two parameter intervals by rational Taylor bounds and tests the cut identity on 16,384 words. It uses only 1/5 ≤ p_c ≤ 1/2.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI

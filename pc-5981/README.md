# PC-5981 · Threshold search for maximum independent sets

A Gibbs seed above a size threshold can be completed by legal single-vertex additions. Assign each competing vertex to one neighbor of a hypothetical target. A random ordering gives a lower bound on the probability of finishing at that target. Summing over subsets pays for the conditioning step. Summing over maximal targets gives a weighted counting inequality for every simple graph.

For fixed degree bound d and activity 1/(d+1), the expected running time is O*(Zλ (2λ)^(−α)), where α is the optimum size and Zλ the hard-core partition function. The proof compares upper bounds under explicit restrictions on multiplicity. It also gives an O*(1.114^n) guarantee in a 399-regular example with α/n between 1/64 and 1/32. Neither the optimum nor the number of optima is required by the algorithm. This is a partial result on the general question.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Use Python 3.10+ with the standard library. The finite probability checks use a recursion over the next legal vertex. The constants are proved by two-sided rational enclosures of natural logarithms. No numerical timing claim is made. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Chakrabarti et al., v2](https://arxiv.org/pdf/2410.23270v2), Definitions 2.4, 3.1 and 3.2, Theorems 4.2, 4.3 and 5.17, and equation (39) for the benchmark.
- [Le Gall and Tamaki](https://arxiv.org/abs/2604.12131) for conditioning and search, [Ozgul and Chakrabarti](https://arxiv.org/pdf/2609.40088) for the open independent-set question, and [the compendium](https://arxiv.org/abs/2610.32595) for context.
- [Sly](https://arxiv.org/pdf/1005.5584) for the tree threshold. [Zhao, Theorem 2](https://arxiv.org/pdf/0909.3354) for the weighted regular-graph bound.
- [Nielsen, BRICS RS-02-15](https://www.brics.dk/RS/02/15/BRICS-RS-02-15.pdf), [Eppstein on enumeration](https://arxiv.org/abs/cs/0407036), [Xiao and Nagamochi on general MIS](https://arxiv.org/abs/1312.6260) and [Senge, section 10.24.5](https://arxiv.org/pdf/2612.01141) for classical comparisons.

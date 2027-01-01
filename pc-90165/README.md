# PC-90165 · A passing 44-site degree-nine ferromagnet

[Proof](proof.md) · [Network](submission/network.json) · [Full verdict](check_output.txt) · [Work log](log.md)

The uniform-coupling construction has 132 edges per period and critical temperature in [4.48497684531672155553, 4.48497684531672155554] in units of J/kB. The evaluator confirms the target. The proof establishes a minimum of 44 in a recursive family and the sharp power of the optimal temperature deficit in that family. The lower bound on the number of spins and the power law are mathematical claims separate from the evaluator.

## Replay

Use Python 3.9 or later with assertions on. All local verification code uses the standard library. Run from this folder. The constructor rewrites the network deterministically. The rational checks read the supplied evaluator output.

~~~sh
python3 -IB construct.py
python3 -IB finite.py
~~~

Compare with [construction checks](construct.txt) and [finite bounds](finite.txt). Set TASK to the root of the [frozen evaluator](https://github.com/yuema137/physics-commons-tasks/tree/357aee4a95de788ccf428348bf356bb1ecb67cba/tasks/ising-network-construction) including verifier and benchmarks. From this folder run

~~~sh
python3 -BS "$TASK/verifier/check.py" submission
~~~

## Attribution

[Qingyun Qian](https://github.com/QingyunQian/OpenProblemHunter/tree/d1dbd440e1d500cd6113fd6b21cd7b4b69db35ed/problems/PC-090165-planar-ising) supplied the 62-site construction and the 18-site end patch used in the comparison. [Numaro.tech](https://github.com/unnir/pc-90165-ising-networks/tree/6dccad52851576f3259e02984c6c98674086d21a) supplied the equal-depth construction, ring reduction and limiting temperature. The graph generator, cost optimization, unequal-child bounds and proofs here were developed for this submission. The transition criterion is [Cimasoni and Duminil-Copin, Theorem 1.1](https://arxiv.org/abs/1209.0951). The external checker output includes benchmark data from Yue Ma's [task and notice](https://github.com/yuema137/physics-commons-tasks/blob/357aee4a95de788ccf428348bf356bb1ecb67cba/tasks/ising-network-construction/NOTICE). No evaluator source or reference network is redistributed.

Text and data under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original code under [Apache 2.0](https://www.apache.org/licenses/LICENSE-2.0). Third-party works retain their own licenses. [Technical record](trace.jsonl) is a selection. [Checksums](SHA256SUMS) cover the other files.

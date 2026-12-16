# How costly are the first decoding ambiguities of the 360-qubit bicycle code?

Denis Titov · Independent researcher

[Proof](proof.md) · [Run report](report.md) · [Development log](log.md) · [Technical selection](trace.jsonl) · [Project page](https://openrsi.foundation/openrsi-physics/#task-ctl-bb360-v2)

The main result is an exact calculation of low-noise logical loss for the code of [Bravyi et al.](https://arxiv.org/abs/2308.07915). For independent X flips and a perfect syndrome, the leading term for maximum-likelihood **logical** decoding is $26{,}528{,}785{,}860\,p^{12}$. A uniformly chosen minimum-weight physical correction has a larger coefficient. The relative difference, measured against that decoder, is about 9.284%. No physical memory experiment, noisy-syndrome performance or change in threshold is claimed.

The calculation exhausts the minimum logical supports, then computes the full distribution of the competing class sizes at the first ambiguous weight. [syndromes.txt](syndromes.txt) has one row per sorted list of sizes followed by the number of syndromes. [orbits.txt](orbits.txt) lists zero-based positions of one weight-24 X support per translation orbit.

## Reproduction

Use Python 3.10 or newer and a C++17 compiler supporting the GCC bit operations, such as Clang. Use assertions. From this directory run

```sh
python3 -IB verify.py --full
python3 -IB verify.py
python3 -IB incidence.py
```

The first command rebuilds the two C++ programs in temporary storage, repeats the exhaustive search and compares both tables byte for byte. The second uses additional pruning. The third audits all 63 histogram rows directly from the supplied representatives with a different algorithm. No third-party library or external data is needed. A successful run prints the numbers in [checks.txt](checks.txt), [quick.txt](quick.txt) or [incidence.txt](incidence.txt). Times vary.

[submission/logical.txt](submission/logical.txt) is an upper certificate for the original [OpenPhysics-Bench task](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/ctl-bb360-v2). The [official output](official.txt) checks only the upper bound. This package contains a computer-assisted proof of the distance, without the LRAT lower certificate required for the higher benchmark milestones. Distance 24 has already been reported. The new claims offered for evaluation are the census, the syndrome histogram and its consequences for noise models.

[SHA256SUMS](SHA256SUMS) lists the release files. The technical record identifies the official inputs by reference and digest. They are excluded from the release.

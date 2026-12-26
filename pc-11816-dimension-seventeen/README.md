# PC-11816 · No fourth basis for the specified triple in dimension 17

**Proposed partial result.** In dimension 17 even one common unbiased vector is impossible. A reduction at 13 gives a reflection to leading order. The next order imposes two constancy tests on opposite Fourier supports. Both are needed in the final verification.

[Proof and exact algorithm](proof.md) · [Internal audit](review.md) · [Work log](log.md) · [Certificate program](check.py) · [Expected output](checks.txt)

Run **python3 -I -B check.py** from this folder with standard Python 3.9 or later and assertions enabled. It requires no packages, network, input files, floating point or randomness. The full calculation checks 506,909 support blocks. The expected last six counts are 506909, 13, 119, 963, 1, 0. The last line of the search is also checked explicitly in the proof.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011816/) · [Original §IV](https://arxiv.org/abs/1611.08962)

The all-primes question is open here. The file trace.jsonl contains selected UTC technical events, including superseded experiments, with personal and local environment details removed. SHA256SUMS covers the seven other files.

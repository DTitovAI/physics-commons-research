# PC-8330 · Seven unlabeled gap witnesses suffice for a six-level spectral certificate and six never suffice there

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

For six real levels of width at most 72, gap witnesses within 0.01 of 9, 12, 28, 32, 67, 70 and 71 force all 15 gap values to within 0.05 up to matching. For the recovered integer example every one of the 5005 subsets of six exact differences admits a competing spectrum with different gap multiset. An exact rational test certifies the seven labels on two short local commutator records with 47 and 57 samples respectively, at absolute raw tolerance $10^{-245}$.

The sharp count concerns gap witnesses alone for the stated spectrum. The decoded signals have 8 and 13 lines. Seven is neither the number of raw readings nor a universal threshold for other spectra. The very high precision and the calibrated spectral comparison limit the scope.

Run `python3 -I -B check.py` from this directory with the Python standard library, assertions enabled. The program proves the finite enumeration claims, verifies every competing multiset for the six-label test, and checks error inequalities with rational arithmetic. The raw readings are generated fixtures, not experimental data. The general argument is in the proof. No official checker verdict or independent validation is claimed.

[PC-8330 · Early local commutators and spectral correlations](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8330) · [Previous proof](https://github.com/DTitovAI/physics-commons-research/blob/5f9a847e3c4a1ccefb87403cd1c42ba9a5418edc/pc-8330-local/proof.md) · [Connelly, Gortler and Theran](https://doi.org/10.1007/s00493-024-00119-x) · [Scrambling review](https://doi.org/10.1103/PRXQuantum.5.010201) · [Xu, Scaffidi and Cao](https://arxiv.org/abs/1912.11063)

[Checksums](SHA256SUMS) cover the other files. Text and data CC BY 4.0. Code Apache-2.0.

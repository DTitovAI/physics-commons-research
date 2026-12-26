# PC-7259 · The Coulomb coefficient cannot be made small

**Proposed negative answer to the [exact question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7259).** At fixed total charge one, spread the density over many distant small clouds. A single orbital gives the exact energy after direct subtraction. The local uniform gas formula still assigns a negative energy of Coulomb order. The normalized discrepancy approaches the magnitude of the classical uniform gas coefficient. This coefficient is optimal even if the other three prefactors are arbitrary finite constants.

* [Proof](proof.md) contains the result, assumptions, references and boundary of the obstruction.
* [Internal review](review.md) includes a second dilation test.
* [Development notes](log.md) and [selected technical events](trace.jsonl) document the work.

Run `python3 -I -B check.py` from this directory with Python 3.9 or later and compare with [checks.txt](checks.txt). The script uses exact fractions for two radial test families. It is a consistency test. The card calls for expert review. [File checksums](SHA256SUMS) cover the other seven files.

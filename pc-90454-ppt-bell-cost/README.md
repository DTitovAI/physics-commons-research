# PPT preparation of Bell mixtures

Proposed partial answer by Denis Titov, Independent researcher. [Full argument](proof.md) · [scope, sources and internal checks](review.md) · [problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3591).

For any fixed largest Bell weight $1/2<F<1$ we give an elliptic-integral formula for the rank-two line and propose that its permutations are the only maximizers over all spectra. At $F=3/4$ the rank-two value is between 0.3495989460 and 0.3495989461 ebits per pair. The isotropic value is below 0.320272. Exact nonbinary costs remain open here. The resource is dilution with vanishing error on the entire block under completely PPT-preserving channels.

Read Sections 2–6 for the matching barriers and realization, Section 7 for two computable certificates and Section 8 for the full strict comparison. The analytic inputs include the boundary polynomial of Qian and Yu, the theorem on zero measures by Bergweiler and Eremenko, and the broadcast inequality of Parentin and Ganardi. Their links and roles appear in the [comparison](review.md).

## Reproduce

Run **python3 -B check.py** in this directory, with assertions enabled (tested with Python 3.9.6, standard library only). Compare the output to [checks.txt](checks.txt). Both vectors and all bounds for the quantitative assertions are included. The exploratory search is not required. Check file integrity with **shasum -a 256 -c SHA256SUMS**.

There is no official automatic verdict for this expert problem. The tests are supplementary. See the [work log](log.md) and [selected technical record](trace.jsonl) for provenance. Earlier file snapshots there are superseded by the files identified in the manifest.

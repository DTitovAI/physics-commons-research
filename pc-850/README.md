# PC-850 · Strict lower bounds at finite hopping range

At range two the trace-condition excess slope has lower bound 1603/(3200π), improving 1/(2π). More generally the leading lower coefficient 2/(πd²) can be improved strictly at each fixed finite d ≥ 2. The proof converts the bubble residue into exterior Fourier equations and uses a rational certificate at range two. The exact optimum remains open.

## Verification

Read [the proof](proof.md) and run `python3 -I verify.py` from this folder, with assertions enabled. Python 3.9+ with the standard library suffices. Rational arithmetic checks the range-two dual functional. The analytical reduction and the use of the cited compactness theorem require mathematical review. See the [recorded output](verification.txt), [work log](log.md) and [replay record](trace/README.md). The local tests do not constitute expert review.

## Sources

- [Muhammet Can Erganiş's problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/18) and [range-one contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/19).
- [Erganiş, version 4, Proposition C.8 and Corollary C.10](https://zenodo.org/records/24720415/files/main.pdf). This compactness result is used as a mathematical input. Its full proof is not reverified here.

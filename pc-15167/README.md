# PC-15167 · Gap-filled regular hyperbolic packings

**Proposed full solution.** For every hyperbolic regular tiling $\{p,q\}$, the packing consisting of all face incircles and the tangent disk in every vertex gap is solid. Every finite relocation preserving radii and disjoint interiors leaves the packing unchanged.

Read [proof.md](proof.md) for the argument, the parameter split and references. Cells minimize the hyperbolic cosine of distance divided by the hyperbolic cosine of disk radius. A common price for side counts works over much of the range. The other cases use a weighted angle bound with a correction between the two ends of an edge. The proof includes nontrivalent vertices of the changed cells.

Run the integer interval certificate from this directory with Python 3.9 or later. It uses only the standard library.

```sh
python3 -I -B check.py
```

Expected output is in [checks.txt](checks.txt). The certificate is part of the proof. The [catalogue](https://openrsi.foundation/openrsi-physics/commons/p/PC-015167/) calls for expert verification and supplies no checker. See [review.md](review.md) for attempts to falsify the argument. A second implementation is optional. In a separate environment containing Python-FLINT 0.9.0, run `python3 -I -B crosscheck.py`. It was tested with Python 3.12.

Sources include [the survey, Section 3](https://arxiv.org/pdf/2202.10797#page=4), [the 1968 paper](https://real-j.mtak.hu/5454/7/StudScientMath_04.pdf#page=31) and [the 1974 criterion and tables](https://real-j.mtak.hu/5460/1/StudScientMath_09.pdf#page=107). The claim concerns the filled packing. The general trivalent conjecture and coverings are outside its scope.

[Technical log](log.md) · [Selected technical events](trace.jsonl) · [File digests](SHA256SUMS)

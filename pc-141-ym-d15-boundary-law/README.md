# PC-141 · YM-D15 · Stress probes near the reflection plane

**Partial result by Denis Titov, independent researcher.** This strengthens [#9036](https://github.com/OpenRSI-Foundation/physics-commons/issues/9036) on the additional interaction test. It does not identify the Yang–Mills fields.

For a time margin $h$ in a unit spatial box, normalize the reflected leading form by $h^4$. The number of eigenvalues above a small threshold $\epsilon$ is of order $h^{-3}\log^4(1/\epsilon)$ with constants uniform in both parameters. A fixed-annulus hypothesis on one radial stress correlation gives the conditional transfer with error of order $u(rh)$ at physical scale $r$. The scalar controls in §5 explain the choice of scale and the error order.

- [Proof](proof.md) with hypotheses, comparison and limitations
- [Internal review](review.md) and [work log](log.md)
- [Tests](check.py) and [recorded output](checks.txt). Run `python3 -I -B check.py` in this folder.
- [Selected technical events](trace.jsonl) and [checksums](SHA256SUMS)

No official checking program for PC-141. The finite controls are supplementary. The project has not independently verified this version.

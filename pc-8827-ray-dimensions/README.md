# PC-8827 · Exponential light decay with all three limiting collision laws and no terminal Rényi dimension at any order above one

**Proposed negative result.** Existence under the stated assumptions and the connection to transport statistics. The example uses a proper opening with bounded measurable position- and angle-dependent retention bounded away from zero. All requested orders and all three measures are evaluated in this class.

For one finite-horizon Sinai billiard law the intensity is asymptotic to $C e^{-\kappa t}$ at a common physical time and the three normalized collision distributions converge, yet the terminal lower and upper Rényi dimensions are 0 and 2 simultaneously for every $q>1$. For $0<q<1$ this law has dimension 2, and the other two laws have dimension 2 for all requested orders. A second retention exchanges beginning and end, and a running-maximum formula uses compensated reflections, flight times and the stable multiplier, with a separate general expression using full spatial transport statistics.

No earlier submission found for PC-8827. The separation of endpoint weights is related to [PC-10230, issue 9671](https://github.com/OpenRSI-Foundation/physics-commons/issues/9671) and [PC-8825, issue 9672](https://github.com/OpenRSI-Foundation/physics-commons/issues/9672). The present construction allows strictly positive retention, different flight counts and a singular endpoint density.

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-008827/) · [Proof and sources](proof.md) · [Internal review](review.md).

The obstruction applies to the question in the stated generality. It makes no claim of failure for smooth prescribed optical coefficients. The single-ray formula applies to the constructed family. The general formula uses full transport statistics with two ordered limits.

Run python3 -I -B check.py in this folder for the [finite checks](check.py) with the Python 3 standard library. Compare with [checks.txt](checks.txt). The problem has no official checking program.

[Work log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

Denis Titov, independent researcher. OpenAI Codex assisted with derivation, drafting and internal checks. Expert review is requested.

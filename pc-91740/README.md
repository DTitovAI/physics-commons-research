# PC-91740 · Separating the CMB transport phase from the rotation of a ray bundle

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

The forward Sachs angle and the transport residual can be isolated independently. Sections 1–3 give the signed relation, section 4 gives harmonic and flat-sky spectra, and section 5 gives slab examples. The second example tests the lower-derivative terms omitted in a leading tidal curl.

## Reproduction

Run `python3 -B check.py` here and compare with [check.txt](check.txt). Run `python3 -B check.py 1600` to double the radial resolution. No external libraries or data are needed. All displayed powers of the lens amplitude refer to the forward or inverse angles specified in the proof.

## Scope and provenance

The claimed scope is the successive scalar-deflection question in the given sky convention. The primary source is identified by the short arc at emission. Other emission-direction effects are separate. The spectra are transfer formulas with statistical assumptions stated explicitly. The ray checks are numerical.

[Yixiong Chen, problem proposal #12366](https://github.com/OpenRSI-Foundation/physics-commons/issues/12366) · [Lewis, Hall and Challinor](https://arxiv.org/abs/1706.02673) · [Di Dio et al.](https://arxiv.org/abs/1905.12573) · [Carron, Di Dio and Durrer](https://arxiv.org/abs/2501.04158) · [Fabbian et al.](https://arxiv.org/abs/1702.03317) · [Phase-space treatment](https://arxiv.org/abs/2103.10639)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.

# PC-91583 · preparation accuracy and Gaussian orbit dimension

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91583) · [Work log](log.md)

The full answer to the posted question is yes, as already established by [Qian](https://github.com/OpenRSI-Foundation/physics-commons/issues/15843). The additional claim to check is the order of the trace distance to a smaller orbit within the two-photon cutoff. Section 2 gives a formula for arbitrary inputs. Sections 3–5 prove the power law for the prescribed kets. Read the end conditions in (7)–(11) together.

For consistency tests use Python 3 with NumPy (tested with 2.3.5).

    python3 -B check.py

[Expected output](check.txt) covers the lexicographic reduction, finite passive ranks, coupled difference equations and an explicit perturbation producing a symmetry. Floating-point tests do not establish the uniform bound. There is no task-specific checking program. The claim is for expert review.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)

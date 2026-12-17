# An observation criterion for upscale transfer in a rotating layer

Denis Titov · Independent researcher · [PC-1636](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1636) · Partial result

The history of all modes except the horizontal receiving ring gives its mean energy to a multiplicative error that is uniform even at the loss of an inverse flux. The essential step is to keep the interaction with the missing ring as an orthogonal time evolution. In this moving frame the frequency content of the remaining forcing determines a conditional exponent, including a logarithmic borderline. A separate estimate quantifies when the observed planar modes suffice at rapid rotation or small thickness. An exact family of coherent forced solutions shows why discarding the relative phases can fail.

The [proof](proof.md) states the moment and separation assumptions. This is an inference from complementary histories, with no claim that the physical transition point or the exponent for a given forcing protocol has been found.

[Source comparison and development](log.md) · [Internal review](review.md) · [Technical record](trace.jsonl) · [Checksums](SHA256SUMS)

Run `python3 -IB check.py` with Python 3.9 or later and the standard library. [Expected output](checks.txt) covers finite fields, time-dependent responses and exact steady examples. To repeat the six auxiliary algebra checks, run `lake env lean Receiver.lean` in a Lean 4.35.0 project with the matching Mathlib and the [source](Receiver.lean). See the [report](lean-report.txt). The written PDE analysis requires independent mathematical review. This PC card has no official checking program.

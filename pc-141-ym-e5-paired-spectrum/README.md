# Measuring the low-energy part that survives phase selection

Denis Titov (DTitovAI) · Independent researcher · Prepared with OpenAI Codex for expert review

[PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E5](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E5/) · Conditional partial result

Two copies of a reflected observable in the same phase bound the squared error left after fitting its response by marker functions that vanish in the selected phase. For sparse orders we prove a sharp worst-case loss. Using every square order gives an exact formula for the onset of spectral contributions outside a fixed fit space. It can detect a positive selected threshold even when the mixed spectrum reaches zero.

1. [Proof](proof.md) · §1 defines the observable, §§2–3 give the sharp subsequence result, §§4–5 prove the signed support identity and the exact square-order result. Section 6 gives the full-space implication and §7 a transfer example.
2. [Internal review and comparison](review.md) · assumptions, failure modes and related submissions.
3. [Checks](check.py) · from this directory run `python3 -I -B check.py` with Python 3.9 or later and assertions enabled. Compare with [the output](checks.txt). The calculation needs only the standard library. Projection identities use fractions. The numerical part checks finite scales with rounding and does not prove the limits.
4. [Work log](log.md) · [selected technical events](trace.jsonl) · [file checksums](SHA256SUMS).

The missing physics is a common positive residual decay rate on a total set of probes in the identified four-dimensional Wilson hierarchy, with the stated phase and measurement inputs. A single observed direction cannot certify the full gap. The block and the general problem remain open.


# PC-91679 · The gamma law at the vertex of a Robin wedge and its first finite-radius correction

Denis Titov · [Proof](proof.md) · [Check](check.py) · [Output](check.txt) · [Log](log.md) · [Technical selection](trace.jsonl)

Sections 2–3 construct a singular harmonic function by a Mellin integral. Section 4 isolates the apex in the finite domain. Sections 5–6 compute both contributions to the first correction and bound the error.

## Reproduction

The proof needs no numerical input. For the independent finite-domain illustration use Python with NumPy and SciPy. The recorded run used NumPy 2.5.5 and SciPy 1.18.1.

~~~sh
python3 -IB check.py
~~~

The two numerical columns use 384 and 768 angular-extension modes. A finite cutoff in log radius and floating-point roundoff remain. The outputs are diagnostic and carry no certified precision.

## Scope and provenance

The claim concerns the stated stationary problem with outward Robin derivative and unit extrapolation length. A time-dependent matched expansion is outside the question. All estimates are for fixed angle.

[Xiaotian Li, problem proposal #17945](https://github.com/OpenRSI-Foundation/physics-commons/issues/17945) · [Grebenkov, Survival in a partially reactive wedge](https://arxiv.org/abs/2609.02665v2)

This folder contains the proposed answer and supporting files. [SHA256 checksums](SHA256SUMS) cover all the other files. Text and data are available under CC BY 4.0 and code under Apache-2.0.

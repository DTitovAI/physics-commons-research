# PC-737 · From one-third coherence to bounded enstrophy

Denis Titov (DTitovAI), Independent researcher. Developed with OpenAI Codex.

**Proposed full mathematical solution to the public question.** Under the stated spatial sine bound at exponent $1/3$ at almost every time, the vorticity stays in $L^\infty_t L^2_x$. The problem asks for some exponent strictly below $1/2$ giving any strict gain over the energy point. These are conditional results for unforced three-dimensional flow with divergence-free $H^1$ data. We do not establish that an arbitrary flow has coherent vorticity.

## Reading order

1. [Main proof](proof.md). Reorient locally at zero crossings, transport positive flux in a widening disc and bound the vorticity mass in any small ball. Use this bound in both parts of the stretching integral.
2. [Second proof](straight.md). At exponent $2/5$ a fixed line, signed convolution, and the Hardy–Littlewood–Sobolev inequality give another route to the required gain. This avoids the delicate moving-disc step.
3. [Limitation](limit.md). A pinched toroidal field shows that the estimate for the positive double integral cannot work with any smaller exponent than $1/3$ on this full class of fields. This concerns a particular estimate. It says nothing about formation of singularities.
4. [Work log](log.md), [verification scope](check_output.txt) and [redacted verification record](trace.jsonl).

## Prior work

The [Physics Commons question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-737) matches the printed [2019 problem on p. 205](https://people.dm.unipi.it/beiraodaveiga/pdf/hbv-127.pdf), with background in the [2016 precursor](https://arxiv.org/pdf/1604.08083). See also [AIM entry 1046](https://raw.githubusercontent.com/MColbrook/AIM/main/problems/1046-does-sub-half-holder-vorticity-alignment-improve-mixed-integrability.md). The angular cancellation and earlier half-Hölder theorem are discussed in [Beirão da Veiga and Berselli (2002)](https://people.dm.unipi.it/beiraodaveiga/pdf/hbv-79.pdf). [Berselli (2023), Theorem 1.1 and Remark 3.3](https://iopscience.iop.org/article/10.1088/1361-6544/ace096/pdf), uses a smallness condition at six prescribed offsets, with a threshold tied to the data and length. Here the finite coefficient in the power bound need not be small. [Tao, Theorem 5.4](https://arxiv.org/pdf/1108.1165) records local strong theory. We use standard Sobolev, potential and ODE facts. The literature check does not certify priority.

## Local checks

Run `python3 -I -B check.py` and compare [the transcript](check.txt). [Flux.lean](Flux.lean) contains seven auxiliary implications. Use `lake env lean /path/to/Flux.lean` in the Mathlib revision indicated by [the compiler report](lean-check.json). No part of the finite enumeration is a hypothesis of the proof. The complete PDE result is not formalized. No independent referee decision or official score is claimed.

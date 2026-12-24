# YM-D15 · Traceless stress tests at separated points

Partial result for [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/). Start with [the theorem](proof.md) and [the scope review](audit.md).

* [Matched assumptions and trace estimate](1-inputs.md)
* [Compact measurement and normalization](2-packet.md)
* [Two and three radii](3-steps.md)
* [Free Maxwell kernel](4-maxwell.md)
* [Detection and stability](5-stability.md)

The analytic result on a matched refinement is conditional. The free kernel calculation is separate. Physical existence, full identification, local cyclicity and the mass gap remain open here.

## Reproduce finite diagnostics

Run from this directory with Python 3 and the standard library.

    python3 -I -B packet.py
    python3 -I -B steps.py
    python3 -I -B maxwell.py
    python3 -I -B symbol.py

Compare with [outputs](check_output.txt). These exercises check tensor identities, sample formal series and finite matrices. They are not a proof checker. See [technical record](log.md) and [file hashes](SHA256SUMS).

Denis Titov, Independent researcher. Work developed with OpenAI Codex. Text and data under CC BY 4.0. Code under Apache-2.0.

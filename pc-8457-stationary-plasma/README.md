# PC-8457 · Surface-order voltage and charge estimates

Denis Titov · Independent researcher · DTitovAI

Proposed full written answer to [PC-8457](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8457). Every stationary bulk limit at the given neutral intensity, at any fixed positive inverse temperature in the classical three-dimensional one-component Coulomb model, admits a stationary square-integrable potential on an extension. This bounds ball-count variance by $C R^2$.

The [proof](proof.md) uses a particle relocation and a concave cap on the voltage. The [source comparison and internal tests](review.md) describe how this goes beyond the earlier periodic theorem. See also the [work log](log.md).

Run `python3 -B check.py` here with Python 3.9 or later and the standard library. Compare [checks.txt](checks.txt). These are checks on the moves, radial averages, signs and Fourier normalization. There is no official program for this question. Independent mathematical review is requested.

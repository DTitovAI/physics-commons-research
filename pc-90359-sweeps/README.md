# PC-90359 · Imaging a rank-one scattering field with two axes

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90359) · [Work log](log.md)

The answer is yes, as Zhang and Cui proved for the posted polyhedral model in [#3396](https://github.com/OpenRSI-Foundation/physics-commons/issues/3396). Sections 2–5 extend the corner argument to globally subanalytic jumps and variable fields using a tilt in the vertical primitive. Section 6 gives a sufficient number of directions per sweep. Section 7 proves a conditional Hölder estimate under bounded complexity and Section 8 tests the need for this qualification. Each direction includes the full transverse covariance on almost every line.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The checks use integers and rational numbers. The failed 58-node extrapolation tests a polynomial interpolation step only. It gives no lower bound on the number of physical directions. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)

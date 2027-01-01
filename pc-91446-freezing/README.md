# PC-91446 · Least RMS cooling for a freezing front

Denis Titov · Independent researcher · DTitovAI

[Proof](proof.md) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91446) · [Work log](log.md)

Using the moving-edge method of Jiarong Ma [#15519](https://github.com/OpenRSI-Foundation/physics-commons/issues/15519), I retain a gain from truncation at every earlier time. A comparison in powers below two and the stopping profile of a single successful rule then give the uniform bound (1). Comparing horizons also gives the derivative of the optimal cost.

Sources and the earlier results used are linked in the [references](proof.md#references). For the local checks run Python 3.9 or later with assertions enabled, using only the standard library.

    python3 -B check.py

The script checks the scalar margin in §3 with exact rational arithmetic, first by adaptive bisection and then with a separate fixed partition and positive series. See the [recorded output](check.txt). These diagnostics do not verify the full theorem. The problem is designated for expert review and has no official checking program.

[Technical record](trace.jsonl) · [File checksums](SHA256SUMS)

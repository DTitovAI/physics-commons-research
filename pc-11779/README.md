# PC-11779 · Sharp constants sqrt(2 pi) and sqrt(pi) on three- and four-punctured Finsler spheres

Denis Titov · Independent researcher

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-011779/) · [Proof](proof.md) · [Internal audit](review.md) · [Work log](log.md)

**Proposed full solution.** For three ends the Jabbour–Sabourau figure-eight bound $c_3=\sqrt{2\pi}$ is sharp, as shown by an invariant triangular unit co-disc and a winding argument. For four ends the involution makes the stable norm reversible, improving $2\sqrt{\pi/3}$ to $c_4=\sqrt{\pi}$. The complete square model includes a check excluding short peripheral geodesics.

The three-end upper bound and the reversible four-end lower bound are due to Jabbour and Sabourau. Section 3 checks the lattice, support forms and action explicitly in view of their Remark 5.5. The two cases have different geodesic requirements. The four-end claim concerns exactly four punctures.

## Sources

[Jabbour and Sabourau, §§1–5](https://ems.press/content/serial-article-files/39032) · [Balacheff and Gil Moreno de Mora, §§3–5](https://ems.press/content/serial-article-files/48631)

## Reproducibility

This is a proof-based question marked for expert verification. There is no official checking program. From this folder, run the following with Python 3.9 or later using only the standard library.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Compare the concatenated output with [checks.txt](checks.txt). The first script tests lattice data and affine lifts. The second computes polars using intersections of half-planes and tests independent controls. The decimal values use floating-point pi. Finite tests supplement the exact arguments in the proof.

[Selected technical record](trace.jsonl) · [SHA-256 manifest](SHA256SUMS). The technical selection includes timestamped work notes, draft texts, computation and comparison records, code and outputs. Some actions, searches, intermediate versions and outputs are omitted. Personal information and local environment identifiers are excluded. This record is partial.

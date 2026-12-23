# PC-14137 · A potential-area bound for linear cosmological transfer and exact finite-observation ambiguity of the minimum order

**Proposed partial result.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-014137/) · [Proof](proof.md) · [Internal review](review.md)

Structural constraints and degeneracies for a freely shaped canonical scalar, including the metric, linear CMB and growth response on finite bands with finitely many transverse visits. Partial on the broader observational reconstruction. No fit to actual observations.

For regular evolution over a compact interval with complete crossings of the edited cell and speeds separated from zero there, the outgoing transfer difference is bounded by a constant times the field-space integral of the absolute potential change. A minimum of order $2m$ can be replaced by any positive even order in radius $r$ at cost $O(r^{2m+1})$. The finite-band prediction sets for these orders have equal closures. For a finite smooth output vector the readings can be preserved exactly at a relatively open dense set of freely shaped wells, without requiring full row rank. Early nearly frozen rolling segments can hide steep fine structure. Window integrals still constrain motion and potential energy, and resolved dilution probes the visited amplitudes.

Use field position as the clock on rolling crossings. A Wronskian and the synchronous density and momentum constraints cancel all potential derivatives in the crossing equations. Compose through unedited turns and tune independent output coordinates along a path of central edits.

[QingyunQian, submission 3212](https://github.com/OpenRSI-Foundation/physics-commons/issues/3212) treats ideal history inversion, averaged well widths, a hypothetical signed mean and an integrated force bound. This adds a derivative-independent stability estimate for coupled linear transfer, changes of the local power and early slopes on the visited orbit, and exact compensation in finite observations at locally constant rank.

[Ma and Bertschinger](https://arxiv.org/abs/astro-ph/9506072) · [EDE review](https://arxiv.org/abs/2302.09032) · [Wang, Ye and Piao](https://arxiv.org/abs/2611.27069) · [Geometric reconstruction](https://arxiv.org/abs/2604.25813)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with version 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Direct and transformed integrations with ideal radiation and dust agreed in both crossing directions. A quadratic and a compensated sextic-core model agreed on three selected exit readings to within 2e-9 in the refined test.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Redacted technical session excerpt](session.jsonl) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI

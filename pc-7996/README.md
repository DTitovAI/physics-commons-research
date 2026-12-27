# PC-7996 · An isolated eigenvalue of the odd corrected transport square for Einstein–Vlasov shells

Denis Titov · Proposed full solution · For expert assessment

For a family of small positive shell masses, the odd corrected transport square has a strictly positive isolated eigenvalue of finite multiplicity below the essential spectrum. A first radial sine trial is concentrated near a slightly eccentric orbit. Its spectral cost above the moving free edge is o(δ), whereas the normalized mixed term is negative of order δ in the shell amplitude δ. The proof derives the essential lower bound on the odd space. An appendix gives the parity argument for equality of the restricted essential spectra under the hypotheses of Wolfschmidt, Theorem 4.3.18 and Corollary 4.3.19.

The construction occupies the outer component as in the source. No conclusion for a regular centre, all equilibria or the spectrum after the additional Antonov term is claimed.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.9 or later with assertions enabled, in this directory. No external packages are needed.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

One program checks the signs numerically with exact relativistic orbit equations and numerical quadrature. The other uses rational arithmetic for the two Kepler variations and a discrete skew-adjointness check. Wrong signs are tested deliberately. The existence argument is analytic.

[Expected output](checks.txt) · [File digests](SHA256SUMS)

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-007996/) · [Günther, Rein and Straub, Remark 6.3](https://arxiv.org/abs/2204.10620) · [Wolfschmidt, §4.3.4](https://epub.uni-bayreuth.de/id/eprint/7337/1/bib_version_A4.pdf) · [Hadžić, Rein and Straub on related Newtonian oscillations](https://arxiv.org/abs/2102.11672)

OpenAI Codex assisted in derivation, drafting and internal checks. The time-stamped technical events are a selection covering the mathematical work and tests. Some searches, commands, attempts, intermediate output and edits are omitted. Local environment identifiers are omitted.  This record does not represent a complete session export.

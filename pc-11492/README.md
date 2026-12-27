# PC-11492 · Growing finite Lenard–Balescu toy hierarchies converge to the Landau limit in every dimension d ≥ 2

Denis Titov · Proposed full solution · For expert assessment

For fixed d ≥ 2, fixed κ > 0 and smooth compactly supported initial data, the tagged component at time Nτ converges in L∞ on each finite time interval with values in L²(M dv) to equation (1.18) of Duerinckx and Le Bihan. A velocity Fourier multiplier bounds creation traces at the actual top by a polynomial in the level. Finite comparison fields have a geometric dissipation bound after successive small localizations. At each fixed depth only the newest return to its own parent survives in the collision flux. The polynomial times geometric boundary error tends to zero.

For radial potentials the tensor is exactly (1.19). In general the unscreened Fourier tensor is used, with an explicit example showing why its isotropic simplification can fail. No convergence rate, fixed-N infinite hierarchy construction or zero-diffusion claim is made.

[Proof](proof.md) · [Internal review](review.md) · [Research log](log.md) · [Selected technical record](trace.jsonl)

## Reproduction

Use Python 3.9 or later with assertions enabled, in this directory. No external packages are needed.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

The first program uses exact label identities and checks the phase derivative on all 873 ordered-parent trees through six old births. The second checks weights, Gaussian returns and the norm of an age integral. The unit bound attempted for one squared weight factor failed. Its correct maximum is 81/64 and boundedness suffices. The numerical diagnostics do not establish convergence.

[Expected output](checks.txt) · [File digests](SHA256SUMS)

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-011492/) · [Duerinckx and Le Bihan, §§1–2](https://arxiv.org/abs/2511.10778) · [Bodineau and Le Bris on the free gas](https://arxiv.org/abs/2602.16440)

OpenAI Codex assisted in derivation, drafting and internal checks. The time-stamped technical events are a selection covering the mathematical work and tests. Some searches, commands, attempts, intermediate output and edits are omitted. Local environment identifiers are omitted. One local path is marked as removed in the failed test record. This record does not represent a complete session export.

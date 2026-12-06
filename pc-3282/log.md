# Work log for PC-3282

6 December 2026 · Denis Titov · Independent research with OpenAI Codex (GPT-6)

The [public activity record](trajectory.jsonl) is a redacted reconstruction of the work and verification outputs. It omits private messages, local paths, credentials and internal model traces. See [sources and limitations](README.md).

1. Read the official problem, the suggested weighted pencil in the tutorial and subsequent work on local gaps and unbounded operators. Reviewed previous issues for overlapping submissions.
2. Separated the energy-normalized domains by congruence and obtained a material-norm condition and a second bound using coordinate commutators.
3. Replaced the low-mode-only estimate by a full residual test, separating the infinite curl kernel from the high transverse complement. Specified when sparse graph-norm trial spaces certify a continuum result.
4. Explored cutoff and inclusion sizes in a square cavity. A crude off-diagonal bound gave no positive radius for the chosen square of side pi/16. Used that the dielectric contrast acts only on the electric component, orthogonal to the kernel. Chose cutoff 12 and reran the entire certificate with rational enclosures.
5. Verified all 98 two-mode inverses and 392 columns' aggregate residual bound. Obtained a weighted gap above 0.15427 and normalized path gap above 0.00131 at radius 0.15. Separately checked exact inertias for a finite ring, 17 path samples and 64 high modes. The finite ring is a control, not a Maxwell model.

## Local reproduction

Python 3.12.14, standard library only. The catalog specifies expert review. No official checker is provided.

```sh
python3 -I verify.py
python3 -I inertia.py
```

The scripts were rerun with assertions enabled. Each output matched its saved file byte for byte. The analytic proof is in [proof.md](proof.md).

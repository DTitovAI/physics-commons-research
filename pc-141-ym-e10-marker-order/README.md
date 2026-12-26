# PC-141 · YM-E10 · Finite marker order in selected-phase spectral tests

Denis Titov (DTitovAI) · Independent researcher · Prepared with OpenAI Codex for expert review

[Problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [Block](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E10/) · [Proof](proof.md) · [Checks and limitations](review.md) · [Work log](log.md)

## Result

A good average across phases can hide a bad spectral test in a particular phase. Even tiny variances measured one direction at a time can miss a different null vector in each phase.

1. Given a common reflected phase realization, a designated signature and suitable quantitative bounds, §§1–4 enclose an entire selected first-difference matrix. The bound on mass in a marker neighborhood comes from the same mixed readings. It need not be a separate assumption. Conservative errors can make the enclosure inconclusive.
2. In §§5–7 the unknown is one spectral inequality in an abstract bounded time-transfer model. One may use arbitrary times and any number of probe insertions. With at most $n$ marker letters per raw string and error $\epsilon$ per string, set $m=\min(n,\lceil\log_2(1/\epsilon)\rceil)$, using $m=n$ for exact data. For an anchored exponent $\alpha$ the worst absolute error has order $(\log m/m)^\alpha$ with only a lower power bound on marker neighborhood mass. Matching upper mass control improves this to $m^{-\alpha}$. The lower examples agree on the entire permitted exact table up to order $m$.
3. Section 8 shows why convergence for fixed probes can miss a spectral threshold when the probe order grows. A model with an arcsine marker law gives the exact cost for squared polynomial weights.

The finite error bounds require calibration and regularity inputs. The minimax theorem concerns an observation model with bounded letters and absolute noise. Unbounded quantum fields are not covered by that rate without additional work. Neither the hypotheses on the matched Wilson family nor inequalities for a total physical probe set are established here. YM-E10 and PC-141 remain open.

## Reproduce the checks

Run Python 3.9 or later in this directory.

    python3 -I -B check.py

Compare with [checks.txt](checks.txt). Only the Python standard library is used. These are exact arithmetic tests of parts of the argument. The continuum statements and all-order guarantees require the written proof. The project specifies expert review for PC-141. No official automatic verdict or independent endorsement is claimed.

[Technical record](trace.jsonl) contains a selection of dated technical events, proof drafts, test versions and results. It omits some searches, commands and intermediate steps. [File digests](SHA256SUMS) cover the other seven files. Text and data are under CC BY 4.0 and code is under Apache-2.0.

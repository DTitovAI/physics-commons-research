# PC-597 · Quantitative spin dependence in relativistic Coulomb matter

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-597) · [Theorem and kinetic estimates](proof.md) · [Fluctuation inequality](fluctuations.md) · [Nuclei](nuclei.md) · [Instability examples](trials.md)

**Proposed result.** Uniformly for arbitrarily small nuclear charges, the relevant spin scale for failure at weak coupling is $q$ of order $\alpha^{-4}$. For a cap $Z$ with $\alpha Z\le 2/\pi$, the two small parameters for stability are $q\alpha^4$ and $q\alpha^3 Z^2$. If either one is larger than a sufficiently large universal constant, some configuration under the cap is unstable. The numerical threshold constants are undetermined.

### Prior result and contribution

The [question as recorded by AIM](https://github.com/MColbrook/AIM/blob/main/problems/1039-a-coupling-bound-independent-of-spin-multiplicity-for-relativistic-matter.md) concerns a proposed spin-independent condition attributed to Lieb and Seiringer, Chapter 8. We used the formulation on that page and the Physics Commons card. The qualitative counterexample is prior work.

* [Zixuan He](https://doi.org/10.5281/zenodo.24767056) gives a counterexample for each fixed positive coupling using [Solovej's charged Bose gas result](https://arxiv.org/abs/math-ph/0406014). We do not use a thermodynamic limit.
* [Jinghong Han, issue 193](https://github.com/OpenRSI-Foundation/physics-commons/issues/193), [pinned proof](https://github.com/youn34756-ship-it/PC-289-F12/blob/5c3aa3f13faee4d9bcdb4e8a7ea6572b039c31c9/PC-000597/PROOF.md). We use his paired trial state, spin determinant and point-nucleus sampling. We choose the number of occupied modes and $N$ on a common scale. Centring at the actual density and estimating kinetic energy per orbital give the quantitative upper construction.
* [Frank, Lieb and Seiringer, Theorem 2.1](https://arxiv.org/abs/math-ph/0610062) is used at and near critical one-centre coupling. The opposite, small-charge regime requires an estimate that remains useful at large $q\alpha$.

The new lower-bound argument uses a positive superposition of autocorrelations of mean-zero functions. A conditional variance estimate pays for the small scales, and localized magnetic exclusion controls the scales on which a cell contains many electrons. The resulting indirect energy bound has order $q^{1/4}$ relative to kinetic energy and the paired trial proves this power cannot decrease. No priority is claimed for the old instability or the mixed-parameter mechanism.

### Checks

In this directory use Python 3.12, keeping assertions enabled. Use the second line in a Lean 4.35.0 Mathlib environment with the indicated file available.

    python3 -B check.py
    python3 -B stress.py
    lake env lean Bounds.lean

[check.py](check.py) enumerates finite analogues of the conditional estimate and independently sums the ordered creation and annihilation matrix elements for small mode sets. The discrete test kernel is specified in the script. [Bounds.lean](Bounds.lean) checks scalar estimates used in (7), the shell reserve, the pair sign and the optimization identity. These tests do not formalize the full many-particle estimates. We request written mathematical review. There is no official checker verdict.

[Additional checks](stress.py) · [Python output for check.py](checks.txt) · [Lean output](lean-report.txt) · [Work log](log.md) · [Selected technical record](trace.jsonl) · [Digests](SHA256SUMS)

OpenAI Codex assisted with the research, derivation, development of tests and drafting.

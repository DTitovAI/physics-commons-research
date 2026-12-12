# Prediction from the statistical history of an incompressible shear

Denis Titov (DTitovAI), independent researcher · [Physics Commons PC-714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714)

**Partial result for mathematical review.** These examples use smooth unforced flows. At every fixed positive viscosity small enough, two ensembles have exactly the same past two-time and three-time velocity moments and all initial polynomial moments. At a later time the difference in the energy of a specified transverse mode pair exceeds 99% of its chosen full scale. The worst-case error tends to half that scale at small viscosity. The isotropic lift is nonergodic under translations.

1. [Two indistinguishable histories](proof.md) gives the precise observations, exact solutions, quantitative gap, minimax argument, isotropic version and comparison to [Evan Schöpke's earlier calculation](https://github.com/OpenRSI-Foundation/physics-commons/issues/84).
2. [Moment threshold](threshold.md) gives a third-order-transfer and spectral reconstruction from finitely many orders of multipoint initial moments with a uniform error budget for a class of shear laws. It proves the converse for the complementary class of growth envelopes. Its error control is theoretical and the order needed may be very large.
3. [Work log](log.md) and [selected verification events](trace/trajectory.jsonl) document development and local checks. The references and attribution are in the two papers.

## Reproduction

From this directory with Python 3.9 or later, standard library only, run

~~~sh
python3 -I -B verify.py
python3 -I -B trace/replay.py
~~~

Compare [the saved output](verification.txt). The finite Markov experiment uses its own compactly supported autocorrelation and a rational time discretization. It is a check of the phase mechanism only. The bound above 99% is proved directly in the continuum by equations (1)–(5).

With Lean 4.35.0 and Mathlib at commit 56a005855ea17e0b0958f73ec801ae140b0a1679, run from a built Mathlib project

~~~sh
lake env lean /path/to/Gap.lean
~~~

[Gap.lean](Gap.lean) proves seven scalar implications. The [local output and axiom lists](lean-check.json) do not certify the PDE, the stochastic arguments or the reconstruction theorem. The catalogue uses expert review and gives no checker. There is no general closure for developed turbulence claimed here.

Written with assistance from OpenAI Codex (GPT-6). No gated benchmark files are included.

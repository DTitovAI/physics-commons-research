# PC-4164 · Equilibrium inside a growing observation window after cooling

Denis Titov · Independent researcher

**Partial written result.** I address the [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4164) on the nearest-neighbour Edwards–Anderson model at positive temperature, with iid centred Gaussian bonds, fair iid starting spins and single-site heat baths. At fixed disorder the law includes the initial and clock randomness. I prove that every subsequential joint limit is supported on Gibbs states and give growing conditional-equilibrium windows almost surely in the disorder. Uniqueness follows in the regimes in Theorem 3, including dimension one. Sequence independence in general dimensions and temperatures remains unresolved.

* [Main proof](proof.md) gives the entropy argument, the conditional defect estimate and a sufficient uniqueness regime.
* [Growing windows](windows.md) gives a quantitative version with a random cut estimate and full exterior conditioning. The distance is averaged over the actual exterior. It does not control every prescribed boundary or a single trajectory.

## Local reproduction

With standard-library Python 3.12 run `python3 -B check.py` and `python3 -B stress.py` from this directory. See [the first output](checks.txt) and test entries in [the technical record](trace.jsonl). For [auxiliary scalar lemmas](Defect.lean) use `lake env lean Defect.lean` inside a Lean 4.35.0 project with matching Mathlib. See [the local report](lean-report.txt). These checks concern finite comparisons and algebra. The official package for the full Lean target was inaccessible. I request mathematical review of the partial results and claim no official verification.

[Development and sources](log.md) · [File hashes](SHA256SUMS)

OpenAI Codex assisted the derivation, source comparison, writing, programming and checks. The UTC record is a selection of technical events including intermediate writes and test results. Personal paths were removed where indicated.

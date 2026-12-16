# PC-4159 · Repeated sampling in a short-range spin glass

Denis Titov · Independent researcher

**Partial written result.** For the [sampling problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4159) motivated by [Read, Sections VII and VIII](https://arxiv.org/abs/2406.13071), I obtain the joint array law under relative weak mixing in the overlap sense. At a common Dovbysh–Sudakov label I obtain independent synchronized within-state cascades and a reduction of the cross-state law to a separate matrix. The constant-cross conclusion follows for atomic labels and when the squared label radius equals the lower edge of the within-state law. The general diffuse-label question remains open. The disorder assumptions include a Gaussian component on every nonempty finite cluster, which is essential to this argument.

Start with [the theorem and assembly](proof.md). The main parts to check are

1. [Thermal fluctuations after conditioning](fibres.md). A small independent Gaussian perturbation acts first on the disorder and then on a countable representation of the overlap row.
2. [Mixed probes](pressure.md). Other blocks cancel from the prediction identity even with just one initial replica per block. The within-block pressure technique extends my [PC-4160 submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1810). Its review is separate.
3. [The diagonal test](diagonal.md) and [successive refinements](refinement.md). The illustrative skew system lies outside the Gibbs model. Refinement has a summable variance cost and may change the conditioning information.

## Local reproduction

Run `python3 -B check.py` and `python3 -B stress.py` from this directory with Python 3.12, standard library only. Compare [the first output](checks.txt) and the test entries in [the technical record](trace.jsonl). The tests illustrate finite identities and failure modes. In a Lean 4.35.0 project with matching Mathlib run `lake env lean Scatter.lean` on [the auxiliary lemmas](Scatter.lean). See [the local report](lean-report.txt). These checks cover scalar steps. The infinite-volume conclusions require mathematical review.

[Development and sources](log.md) · [File hashes](SHA256SUMS)

OpenAI Codex assisted the derivation, source comparison, writing, programming and checks. The UTC record is a selection of technical events including intermediate writes and test results. Personal paths were removed where indicated.

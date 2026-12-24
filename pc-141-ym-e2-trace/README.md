# YM-E2 · A single trace test and long-time bounds

Start with [the main statements](proof.md), then see [invisible masses](1-shells.md), [tail identities](2-tail.md), [gapless laws](3-resolution.md), and [genuine stress generators](4-charge.md). The trace edge is recovered from a same-separation comparison. No positive value for that edge has been proved in the chosen Yang–Mills component.

## Inputs and relation to earlier work

* [PC-141](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) and the [YM-E2 task](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E2/) provide the question, the positive bump observation and the example of removing a shell. [YM-A7](https://openrsi.foundation/openrsi-physics/yang-mills/YM-A7/) concerns a dense family for a full gap. [YM-D7](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D7/) specifies component selection, order of limits and the leading trace coefficient. I take the reconstruction properties as assumptions as formulated on the [roadmap](https://openrsi.foundation/openrsi-physics/data/yangmills.json).
* [Jacob Hollenbeck, #693](https://github.com/OpenRSI-Foundation/physics-commons/issues/693), [Lemma 1](https://raw.githubusercontent.com/JHollenb/physics-commons-results/1ea97df7f0575841cb8b8a5344927349856627cc/PC-141/continuum-criterion.md) and [Grigory Rubtsov, #5218](https://github.com/OpenRSI-Foundation/physics-commons/issues/5218), [§2](https://raw.githubusercontent.com/rgbeast/ym-spin-two/a6ab2a556c734757a9512c7fa75dfe73c84b50b1/submission/proof.md) already handle null polarizations. Compare also [Anton Ragin, #4925](https://github.com/OpenRSI-Foundation/physics-commons/issues/4925) on the sharp spin-two implication. Part I includes the null argument to separate that issue from the zero-momentum atom. This paper asks for a threshold **within the scalar trace**, with no spin-two gap input.
* [Karateev, arXiv:2012.08538](https://arxiv.org/pdf/2012.08538), §3 and (3.51), for the conserved stress spectral decomposition. Part II works with positive measures and fixes all factors directly by radial integration. The separated tail identity and mixed ratio here use that standard decomposition. No priority claim is made for general stress sum rules.
* [Dütsch and Rehren, math-ph/0209035](https://arxiv.org/abs/math-ph/0209035) provide context on generalized free fields and the subtleties of a translation-generating stress tensor. Part III uses only an explicit differentiated field with zero translation charge. No assertion about a singular generator is used.
* [Rubtsov, #5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096) studies transfer from mixed measurements. Here all positive-gap tests are in one phase. My [#6396](https://github.com/OpenRSI-Foundation/physics-commons/issues/6396) treated short-time spin-two tests and [two canonical components at finitely many times](https://github.com/DTitovAI/physics-commons-research/blob/a52f43490fed144f90c3a9fafe848a8954d0ee16/pc-141-ym-e5-short-time/3-control.md). Part IV uses its integer copies idea. The derivative span now allows dependent readings and arbitrary separated stress cumulants, a continuum of possible trace edges for one table, and a separate improved-stress construction preserving a prescribed leading trace asymptotic under a base-theory hypothesis.

## Checks

Use Python 3.9 or later, standard library only, from this directory. Run the scripts with assertions enabled.

    python3 -I -B shells.py
    python3 -I -B tails.py
    python3 -I -B matching.py

[Output](check_output.txt) · [audit and limitations](audit.md) · [technical record](log.md) · [selected verification reruns](trace.jsonl) · [file hashes](SHA256SUMS)

The scripts are finite controls. No official checker is supplied for this block. The analytical proofs and the stated hypotheses require review.

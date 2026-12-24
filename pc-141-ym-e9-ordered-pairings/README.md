# YM-E9 · Ordered time pairings

**Denis Titov · Independent researcher · Physics Commons PC-141**

**Claim.** A conditional partial result on representatives, with two alternative sufficient conditions. The theorem takes periodic limits and a matched target as inputs. It constructs vectors close in ordered norm to the prescribed word vectors and with genuine inner mesh limits of Gram and time pairings. An uncorrected inner limit need not exist.

- [Proof](proof.md) states the precise hypotheses in §1. The simultaneous correction is in §§3–5.
- [Majority criterion](majority.md) gives the same conclusion with vacuum probability uniformly above one half and a bounded cube-root sum. It uses separated readings of all fixed orders and single-phase clustering bounds. Its last section gives an obstruction at a limiting weight of one half for abstract transfers. This threshold does not refer to the Yang–Mills mass gap.
- [Finite example](example.md) separates the two kinds of limits.
- [Two-section criterion](sections.md) supplies a Wilson test for the scalar hypothesis and a direct bounded-coefficient application.
- [Work log](log.md) and [check output](check_output.txt) specify what was checked. The [timed replay](trace.jsonl) includes only five technical checks, with UTC timestamps. It is not an export of the original discovery session.

## Scope

The result is conditional for each group separately. The short-period condition and the full calibrated word and phase hypotheses on the physical trajectory have not been proved here. The main conclusion allows mesh-dependent linear combinations and arbitrarily small additional time support. It does not preserve a single prescribed discretization exactly. Nothing here settles the entire block or the Yang–Mills Millennium problem. No priority claim is made for standard matrix, transform or high-temperature comparison facts.

## Earlier work

- [Official question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000141/) · [YM-E9](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E9/) · [roadmap data](https://openrsi.foundation/openrsi-physics/data/yangmills.json).
- [#4762](https://github.com/OpenRSI-Foundation/physics-commons/issues/4762), [manuscript §9](https://github.com/hmyuuu/OP/blob/0a4e194404d911bc078cf221c05dbbe819e74731/problems/PC-141-YM-E8/proof.md), crediting Huai-Ming Yu and Qingyun Qian. The separated diagonal estimate motivates the moment bounds. This work addresses the remaining fixed-volume convergence issue by adjusting the representatives.
- [#4770](https://github.com/OpenRSI-Foundation/physics-commons/issues/4770), [Huai-Ming Yu, §4](https://github.com/hmyuuu/OP/blob/0f40d6c7c9f360bedbc95591d15dce06c09a6b28/problems/PC-141-YM-E1/proof.md). The supplement adapts the rectangular enlargement method to an earlier period and an independence test.
- [#5096](https://github.com/OpenRSI-Foundation/physics-commons/issues/5096), [Grigory Rubtsov on phase selection](https://github.com/rgbeast/ym-e10/blob/cf9370ead8df2c8e1e7ce2a5202d0c4d8713e1ef/selection.tex). Identification of a selected target remains a separate input here.

## Reproduction

Use Python 3.9 or later, standard library only, in this directory. Run with assertions enabled.

```text
python3 -I -B test_atoms.py
python3 -I -B test_repair.py
python3 -I -B test_slices.py
python3 -I -B test_scale.py
python3 -I -B test_majority.py
```

The scripts check exact identities and finite numerical controls. They cannot establish infinite-volume assumptions. There is no automated Commons checking program for this question. SHA256SUMS covers every other file in this folder.

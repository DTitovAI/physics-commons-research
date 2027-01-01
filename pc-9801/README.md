# A fixed retained zero detects breakdown for periodic De Gregorio flows with Hölder vorticity

Denis Titov · [Physics Commons PC-9801](https://openrsi.foundation/openrsi-physics/commons/p/PC-009801/) · Proposed improvement of the published record for expert review

The entire smooth criterion in (7.1) of Chen is recovered with prior credit to Sun. The proposed advance extends the criterion to transported C^α data for 0<α<1, arbitrary mean and unrestricted zero set, with a pointwise test at individual labels.

Delete the isolated strict upward crossings from the initial zero set. At a finite maximal time T, one fixed remaining label has strain at least |m| cot(|m|(T−t)/2) whenever |m|(T−t)<2π, with value 2/(T−t) for mean m=0. Continuation is equivalent to finiteness of the positive-strain integral at each remaining label separately, with no uniform bound over labels required.

I claim no priority for the original smooth statement. The local solution class is specified in §1. Accumulation points, contacts and zero intervals are retained. The pressure computation is used on smooth approximants and only the integrated inequalities pass to the limit. No global Hölder regularity or optimality of the growth coefficient is claimed.

## Files

* [Proof](proof.md) and [internal checks of the arguments](review.md)
* [First check](check.py), [second check](crosscheck.py), [output](checks.txt)
* [Work log](log.md), [selected technical events](trace.jsonl), [checksums](SHA256SUMS)

## Prior results and references

I found no earlier submission under this number in the checked catalogue, contribution register or open and closed submission texts. Sun, Theorem 8.1 of Weak sign arcs, already proves the smooth finite-sign criterion. Sun also gives a smooth global-regularity preprint. A prior smooth fixed-label argument is linked below. The new scope proposed here is the combination of a winding reduction, a one-sided test and a full terminal interval estimate at a single retained label for Hölder transport.

[Chen, Theorem 3 and §7](https://arxiv.org/pdf/2107.04777) · [Hou, Qin and Song](https://arxiv.org/abs/2611.36523) · [Sun, Theorem 8.1](https://hexagonmath.org/pdf/2612.01647v1) · [Sun, finite zero set](https://hexagonmath.org/pdf/2612.05422v1) · [Sun, pressure and smooth result](https://hexagonmath.org/pdf/2612.05437v1) · [Earlier single-positive-strain case](https://hexagonmath.org/pdf/2612.00816v1) · [Earlier smooth fixed-label test](https://itsdavis.com/solved-conjectures/results/de-gregorio-circle/proof/)

## Reproduction

Run in this directory with standard Python 3 and assertions enabled.

```sh
python3 -I -B check.py
python3 -I -B crosscheck.py
```

The pressure identity is checked on 15552 coefficients of 576 profiles. Exact rational chord computations compare 288 crossing lists, including close roots. The Riccati identity check uses floating point. These tests concern individual steps. The card specifies expert verification and provides no official checking program.

Text and data CC BY 4.0. Code Apache-2.0.

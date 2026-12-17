# Two routes to the one-electron exchange constant

Denis Titov · Independent researcher · [PC-5586](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5586)

**Partial written result for mathematical review.** The sharp one-electron constant suffices at any occupied rank $n$ if the orbital matrix density is a nonnegative sum of at most $n+1$ fixed rank-one directions. The densities may overlap. More generally any two nonorthogonal directions can be used in the edge construction if their integrated weights sum to at least one. A perturbation estimate allows spatially varying directions.

A second sufficient condition uses an upper bound on the second angular moment. It includes complex rank three with 4% excess allowed in the covariance test, and real ranks three and four with 4% and 0.5% respectively. These percentages specify a condition on the input. The energy bounds use the exact one-electron constant.

- [Spatial classes, perturbations and overlapping densities](proof.md)
- [Weighted angular projection and a sharp obstruction for that test in complex rank four](angular.md)
- [Technical work log](log.md)

[Ye Li](https://arxiv.org/abs/2612.19596) reports a very close universal bound and treats two electrons. This work targets new restricted classes. It does not lower the universal numerical bound or decide the unrestricted conjecture.

## Reproduction

```sh
python3 -B check.py
python3 -B stress.py
shasum -a 256 -c SHA256SUMS
```

[check.py](check.py) uses the standard library. Its [output](checks.txt) gives exact comparisons. The additional [numerical tests](stress.py) use NumPy 2.3.5 and Python 3.12. [Exchange.lean](Exchange.lean) verifies scalar identities, tangent and rational comparisons. Run `lake env lean Exchange.lean` in Lean 4.35.0 with Mathlib. [Local report](lean-report.txt). No formal proof of the exchange theorem is supplied. The official package probe returned HTTP 401.

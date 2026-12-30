# PC-91387 · Sharp candidate-list bounds for pretty good measurements with noncommuting matrix endpoints

Denis Titov (DTitovAI) · proposed partial result, for expert review.

[PC-91387 · Are regular simplices extremal for quantum state discrimination with candidate lists?](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91387) · [Proposal #13624](https://github.com/OpenRSI-Foundation/physics-commons/issues/13624) · [Lee and Lami](https://arxiv.org/abs/2609.28440) · [Rødgaard](https://raw.githubusercontent.com/FSD-roedgaard/fsd-research/eae163b3d3db884fabc7e0426cba7885360cd984/papers/candidate-list-discrimination/main.tex) · [14616 proof](https://github.com/gitchw/physics-commons-contributions/blob/556d2db9de71d59dc951640127f6deb8333d5e3b/pc91387/proof.md) · [15466 proof](https://github.com/JRMark-Lab/openphysics/blob/da310a7c6fc6f444aa7b2b5a0a4073ae6592617b/PC-91387/README.md)

[Proof](proof.md) · [Development notes](log.md) · [Technical selection](trace.jsonl) · [File hashes](SHA256SUMS)

Let $G=Q\otimes X+(I-Q)\otimes Y$ in label blocks, with $Q$ an orthogonal projection and $X,Y$ positive semidefinite. For all list sizes the simplex bound $e([N])\le(1+\sqrt{1-k/N})^2 B_k$ holds if the endpoints are ordered in the positive semidefinite order, or if the label projections compressed to the range of $Q$ or its complement commute. In the ordered case the proof also gives a refined coefficient and all positive-error equality cases.

## Relation to prior work

[Submission 14616](https://github.com/OpenRSI-Foundation/physics-commons/issues/14616) proves the sharp factor for two Gram eigenvalues and gives a scalar row argument. [Submission 15466](https://github.com/OpenRSI-Foundation/physics-commons/issues/15466) resolves pairs for common-scale projection signals. Here the Gram spectrum can have arbitrarily many distinct values, and the nonzero eigenvalues within one signal may differ. The proof uses the row argument of 14616 with a different trace test, and a separate distance argument for incomparable endpoints.

These classes include rank-one label projections with arbitrary weights. The common projection form is a restriction. I have no proof for arbitrary Gram matrices and no general conclusion for incomparable endpoints with noncommuting compressed labels.

## Local checks

Run `python3 -IB check.py` in this directory with Python 3 and NumPy. Compare the summary with [check.txt](check.txt). The [program](check.py) requires no network or data download.

The script recomputes the PGM on 1,497 proper lists and compares errors with the Gram formula, including equality cases and incomparable endpoints. The catalogue lists expert review and provides no automatic checker.

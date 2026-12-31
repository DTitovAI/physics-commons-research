# PC-91444 · A positive prefactor for a displaced vacancy

Denis Titov · full solution

I obtain convergence of √d F_d to a number strictly between zero and infinity over all even d. The proof describes it by a regularized determinant and a two-dimensional minor. A numerical evaluation of the exact limit is not claimed.

Two logarithmic intervals carry a Dirichlet reference operator. Its inverse has a rank-two correction of order 1/log d on localized sources. The two independent bounded modes give a determinant factor cancelling the two powers of the interval length.

[Proposal #14215](https://github.com/OpenRSI-Foundation/physics-commons/issues/14215) and [Zhang and Cui](https://github.com/DelicateNorman/vacancy-overlap/blob/1f115607a236a41abcb1bd60d3df3d414ca5122c/proof.pdf) give the logarithmic exponent and the largest excitation asymptotic. I use their sign transform and positive comparison, reproduced in §1, and evaluate the order of the singular determinant correction including its nonzero prefactor.

## Verification

Read the [proof](proof.md) and run the following in this directory.

```sh
python3 -B check.py
```

Use Python 3.9 or later with NumPy and assertions enabled. The script compares the two projection formulas, evaluates the reference product and inverse, and compares two exterior quadratures. Values for compressed matrices depend on the cutoff. The limiting statement is analytic. Rounding may vary with the platform. See [expected output](check.txt). No official checking program is listed.

[Work log and sources](log.md) · [Selected technical record](trace.jsonl) · [File hashes](SHA256SUMS)

Text and data under CC BY 4.0. Code under Apache-2.0.

## Comparison with earlier work

Xinglang Zhang and Zhiqing Cui announced the same positive finite limit before this submission ([announcement on #14215](https://github.com/OpenRSI-Foundation/physics-commons/issues/14215#issuecomment-8201005125), 29 December 2026, 21:50 UTC). [Zhang and Cui’s prefactor proof](https://github.com/DelicateNorman/vacancy-overlap-prefactor/blob/e10fe4ece64cbd11550040326d7a034b084244b5/proof.md) therefore has priority for the announced conclusion. The proof here differs at the junction, using two bounded modes and their coupling in a finite-dimensional determinant. I make no claim of priority for the limit.

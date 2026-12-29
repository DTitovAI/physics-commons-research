# Three-dimensional Riesz jellium at unit density

[PC-10366](https://openrsi.foundation/openrsi-physics/commons/p/PC-010366/) · **Partial result** · [proof](proof.md) · [internal review](review.md) · [work log](log.md).

For every exponent from 1 inclusive to 3 exclusive, the possible gain over the predicted BCC or FCC candidate is less than 0.306% of the magnitude of its renormalized energy. At Coulomb the lower bound in the unordered-pair convention is strictly above −1.4481058. One relaxation admits a nonrealizable measure that beats both lattices for every exponent even with the sphere-packing inequalities of (2). No physical counterexample, exact minimum, or proof of the change of minimizer is claimed.

The comparison after Theorem 1 credits [Eriksson, v1, Theorem 1.4(iii)](https://airr.science/papers/ARR-2026-3P8GA555VQ9X2BB2/versions/v1/) at both 3/2 and 2. The original numerical thresholds and proof are retained.

## Reproduce the certificates

Use Python 3.9 or later, standard library only, with assertions enabled. Run from this directory. No external data download or optimizer is needed.

```sh
python3 -B bounds.py
python3 -B obstruction.py
python3 -B crosscheck.py
python3 -B compare.py
```

- [bounds.py](bounds.py) calls [certificate.py](certificate.py) for polynomial signs, short pairs and the geometric gain. It then checks the continuum bound, the relative error, and the Coulomb numbers.
- [obstruction.py](obstruction.py) reads [grid.txt](grid.txt), a list of 680 nonnegative integers in the order specified in §6. It checks the Fourier weights and the separation from both lattices.
- [crosscheck.py](crosscheck.py) checks the transform and the weights with different identities. It shares the interpolation matrix and original weights with the other programs for comparison.
- [compare.py](compare.py) recomputes the two pointwise ratios using the same mesh values and the printed comparison data.
- [Exact output](check_output.txt) concatenates the four runs in this order. [SHA256SUMS](SHA256SUMS) covers the accompanying files. These are internal checks. The problem lists expert verification.

[Selected technical events](trace.jsonl) include exploratory calculations. The proof and the four commands above specify the final result.

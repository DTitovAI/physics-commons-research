# Uniform three-point bound for 3D Riesz jellium

[PC-10366](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10366) · **partial result** · [proof](proof.md) · [checks](checks.txt) · [internal review](review.md) · [technical log](log.md).

The maximum possible energy improvement over the proposed BCC or FCC crystal is below **0.29995%** throughout the interval from 1 inclusive to 3 exclusive, with arbitrary periodic bases and the unrestricted infimum. At unit density and Coulomb exponent, the lower bound in the unordered-pair convention is −1.4480345987090102. Global minimization is open.

## Reproduction

Use Python 3.9 or later with assertions enabled. Only the standard library is needed. Obtain both sibling directories from this revision. The two-point input is [pc-10366](../pc-10366/README.md). Run from this directory.

```sh
(cd ../pc-10366 && python3 -B bounds.py && python3 -B compare.py)
python3 -B radial.py
python3 -B angles.py
python3 -B range_bound.py
python3 -B audit.py
```

The first line checks the earlier interpolation and gives the pointwise comparisons. Its outputs are included in [the earlier directory](../pc-10366/check_output.txt). The next four commands in order produce [checks.txt](checks.txt). The first three of those certify the new lower bound. The last repeats the angular argument with a different polynomial evaluation and checks two finite configurations. It shares the geometric and radial machinery. See [hashes](SHA256SUMS) and the [input hashes](../pc-10366/SHA256SUMS).

[Selected technical excerpts](trace.jsonl) record exploratory and intermediate versions. Only the files linked above specify the certificate. The problem uses expert verification.

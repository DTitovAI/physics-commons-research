# Sharp two-branch elevation for general qubit measurements

Denis Titov · Independent researcher · [PC-280](https://openrsi.foundation/openrsi-physics/#commons/p/PC-280)

## Result and scope

For a single two-qubit Werner state, every finite collection of finite POVMs on each side admits a shared-randomness model for all joint outcomes through visibility
$$
 U(U(0.6888))>0.5751923676,\qquad
 U(R)=\frac{(b+1/2)R}{R+b},\qquad b=\frac{1+2\sqrt3}{4}.
$$
I submit a proof of [Dave Goel's Conjecture 7.5](https://hexagonmath.org/pdf/2612.01720v1#page=24) for the entire interval $[0.55,0.70]$. This establishes the sharp value for the specified two-branch inclusion. The general problem of equality with the projective threshold remains open here. I request independent mathematical and priority review.

* [Proof](proof.md) covers the binary, planar and four-direction cases including arbitrary unequal radii in the dual problem. The key is to deepen the polar cutoff only on selected longitudes and to retain part of the fourth direction's payoff.
* [Uniform estimates](parameters.md) prove the boundary strip directly and verify the remaining two-parameter region by a finite rational certificate.
* [Numerical starting value](input.md) describes an independent replay of a previous projective model. The transfer theorem is stated separately for any admissible starting value.

## Comparison

[QingyunQian's challenge #2253](https://github.com/OpenRSI-Foundation/physics-commons/issues/2253) points out the stronger benchmarks. [B. Chen, #780](https://github.com/OpenRSI-Foundation/physics-commons/issues/780) obtained 0.501 for arbitrary POVMs. [Goel, v1, Table 3](https://hexagonmath.org/pdf/2612.01720v1#page=22) gives $627669/1118930=0.560954662\ldots$ for the unrestricted two-sided class. His value $U(U(0.6888))$ already applies in the ternary or coplanar class. The new step removes this restriction on both parties. The same starting model is used. My [earlier #306](https://github.com/OpenRSI-Foundation/physics-commons/issues/306) concerned special measurement shapes on one side. Its larger numbers do not apply to the unrestricted question. This is a submission to PC-280 only.

Other background includes [the original problem setting](https://arxiv.org/abs/1405.7321), [Hirsch et al.](https://arxiv.org/abs/1609.06114), [Zhang and Chitambar](https://arxiv.org/abs/2309.09960) and [Renner](https://arxiv.org/abs/2309.12290). The steering threshold differs from the two-sided Bell question. The method history is in the [work log](log.md).

## Reproduction

Run from this directory, with assertions enabled.

```sh
python3 check.py
python3 stress.py
python3 propose.py
```

[check.py](check.py) requires only the Python standard library and [tree.json](tree.json). Compare [the recorded output](checks.txt). [stress.py](stress.py) checks 256100 edge samples and the failure of a uniform cap. [propose.py](propose.py) is an optional floating search for the subdivision, tested with NumPy 2.3.5. Its output may depend on rounding. For an optional replay of the seed use [seed.py](seed.py) with NumPy and the two external files linked in [input.md](input.md). They are not included here.

[Transfer.lean](Transfer.lean) checks auxiliary algebra only. In a Lean 4.35.0 Mathlib environment run `lake env lean Transfer.lean`. See [Lean report](lean-report.txt). The [OpenPhysics-Bench PC task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) verifier was invoked on this written result directory. It expects a full `Solution.lean` and returned [this message](check_output.txt). No formal milestone is claimed. [Selected technical history](trace.jsonl) and [checksums](SHA256SUMS) are included.

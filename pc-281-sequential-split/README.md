# A depth bound for sequential locality of Werner states

Denis Titov · Independent researcher · [PC-281](https://openrsi.foundation/openrsi-physics/#commons/p/PC-281)

## Result

For one noisy two-qubit singlet of visibility $v$, the entire sequential table has a time-ordered local model whenever one party has at most $n$ rounds, the other has any finite number, and
$$
      0\le v\le\frac{1}{3-(73/273)^{n-1}} .
$$
All local instruments, finite memories and adaptive choices are allowed within these round bounds. At $n=2$ the guarantee is $273/746=0.3659517426\ldots$. Every pair of local filters with joint success of positive probability therefore leaves a Bell-local state for arbitrary finite final measurements. On $1/3<v\le273/746$ the input is entangled, and a time-ordered violation would require at least three rounds on each side.

This is a partial result for PC-281. No violating state is exhibited. The sufficient visibility decreases to $1/3$ with depth and gives no entangled example covered uniformly over all lengths.

* [Proof](proof.md) constructs a common law for the complete tree of outcomes and proves the filtering consequence.
* [Refinement lemma](split.md) preserves every prefix probability while increasing the first moments available at the next round. Its scalar inequalities are verified with rational bounds over the whole interval.

## Sources and comparison

[Gallego et al.](https://arxiv.org/abs/1308.0477) describe the distinction between time-ordered locality and hidden nonlocality. [Hirsch et al.](https://arxiv.org/abs/1606.02215) give entangled two-qubit Werner states local after arbitrary filtering, with 0.3636 in Section 2 and Fig. 2 and 0.3656 near Theorem 1. They raise the question of sequential measurements in Section 3. A separate model chosen after learning a filter need not have compatible prefix probabilities for different filters. The new conclusion supplies one causal model before either initial choice. My comparison is to these results. I request an independent novelty check.

For initialization I use the exact qubit steering result of [Zhang and Chitambar](https://arxiv.org/abs/2309.09960) and [Renner](https://arxiv.org/abs/2309.12290) in the geometric formulation of [Goel, Remark 6.1](https://hexagonmath.org/pdf/2612.01720v1#page=18). All subsequent refinements are proved here.

## Reproduction

Run with Python 3 and assertions enabled in this directory.

```sh
python3 check.py
python3 stress.py
python3 explore.py
```

[check.py](check.py) uses only the standard library. The [recorded output](checks.txt) covers 932 closed subintervals and the first six depths. The induction in the written proof gives all finite depths. [stress.py](stress.py) uses NumPy to check sampled budgets and to integrate the moments on each slab by quadrature. [explore.py](explore.py) uses a coarse floating grid to illustrate the directional-weight search. It is diagnostic only. Both were tested with NumPy 2.3.5.

[Reserve.lean](Reserve.lean) verifies auxiliary algebra. In a Lean 4.35.0 Mathlib environment run `lake env lean Reserve.lean`. See [Lean report](lean-report.txt). The [OpenPhysics-Bench task](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) verifier on this written result directory returned the [missing formal solution message](check_output.txt). A full `Solution.lean` for the existence question is not supplied. No formal milestone is claimed.

[Work log](log.md) · [Selected technical history](trace.jsonl) · [Checksums](SHA256SUMS)

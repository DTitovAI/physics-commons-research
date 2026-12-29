# Three lowered eigenvalues and a spectral tail bound

Partial result for [Physics Commons PC-270](https://openrsi.foundation/openrsi-physics/#commons/p/PC-270) by Denis Titov, independent researcher. AI-assisted mathematics and verification with OpenAI Codex.

For any rank-three projection $Q$ in any finite bipartite dimension $m,n\ge2$, the state
$$
 \rho_t=\frac{I-tQ}{mn-3t}
$$
is absolutely separable for $0\le t\le 1000000/1502822$. The previous sufficient endpoint in [Huai-Ming Yu's submission #10876](https://github.com/OpenRSI-Foundation/physics-commons/issues/10876) is $1000000/1502947$. For example the new interval contains $t=3327/5000$.

The geometric step is to find twelve mutually orthogonal product vectors perpendicular to a prescribed three-plane in $5\otimes5$. It forces the sum of eigenvalues 4 through 15 of a block-positive matrix, in descending order, to be nonnegative. This improves the lower bound on the squared spectral tail in Yu's argument. It closes about 4.23% of the former gap in $t$. Neither optimality nor the full equivalence of absolute PPT and absolute separability is claimed.

## Read in this order

1. [Proof and numerical bound](proof.md). The comparison with #10876 is in §§2–3. [Source notes](sources.md) identify the earlier inputs.
2. [Rank-three reduction](reduction.md). Details of the dimension reduction used here, credited to Yu.
3. [Two-copy argument](defects.md). The unconditional bound used in the proof and a conditional restriction on a putative witness at $t=2/3$. The interval above the stated guarantee and through $2/3$ remains open here in general.
4. [Technical log](log.md) and [selected technical records](trace.jsonl).

## Reproduce

From this directory, with Python 3.9+ and its standard library, run

~~~sh
python3 -ISB verify.py
~~~

Compare with [checks.txt](checks.txt). This checks rational arithmetic including two negative controls. The geometric dimension argument and operator identities are on paper. An optional diagnostic with NumPy uses

~~~sh
python3 -IB matrix_check.py
~~~

See [matrix_checks.txt](matrix_checks.txt). Small variations in floating-point output are immaterial. The matrix samples check conventions for the two exterior compressions and partial traces.

In a Lean 4.35.0 project with the matching Mathlib release, use the absolute path to [submission/Solution.lean](submission/Solution.lean) as the file argument to `lake env lean`. The four auxiliary lemmas compiled locally. They check the scalar projection inequality for weights of total mass twelve, a tangent bound for the last nine slots, the one-column implication for $s$, and the conditional endpoint implication. They do not include the geometric existence theorem or the full equivalences requested by the official verifier.

The [PC-270 package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/9109ff33bb3e8ef87269d0188ba0075fe0f8a097/tasks/PC-000270) registers a checker for two global equivalences. Run its unmodified tests/verifier/check.py with this submission directory as argument. The local attempt stopped before comparison because the specified Linux environment was absent. [Exact checker output](check_output.txt). There is no passing checker verdict or score claimed here. Please evaluate the partial mathematical statement as a written proof.

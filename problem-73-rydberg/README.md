# A 3.53118 exposure floor for a bit-flipped CCZ under global drive

**Post-freeze follow-up to D21.** The lower bound **3.53118** strengthens the approximately **3.503** reported for [D21](https://openrsi.foundation/openrsi-physics/#D21). I am submitting this improvement for post-freeze review only. I do not claim credit under the 24 November 2026 source cutoff.

Denis Titov (DTitovAI), independent researcher. Research and computation with OpenAI Codex (GPT-6).

For [Physics Commons Problem 73](https://openrsi.foundation/openrsi-physics/#task-frontier-rydberg3-exposure) the dimensionless integrated Rydberg population of **every exact bit-flipped CCZ** in the shared-drive, perfect-blockade model satisfies

$$
\Omega_{\max}T_R\ \ge\ \frac{31060611855295}{8796093022208}\ >\ 3.53118.
$$

The [official local replay](check_output.txt) returns **valid, L4, 100**. The increase over D21 is about **0.028**. The threshold of 3.5 was already reached before this submission. Neither the exact optimum nor the existence of a pulse attaining this bound is claimed.

The [proof](proof.md) also gives a bound for imperfect endpoints. If each final spinor lies within Euclidean distance $\epsilon\le1/70$ of the corresponding ideal spinor for a common phase, the exposure is at least $31060611855295/8796093022208-140\epsilon^2$. In particular it is still greater than 3.5. This corollary has a separate proof and [coefficient check](robust_output.txt).

## Reproduction

The primary witness is [submission/certificate.json](submission/certificate.json). For the separate 7 December file, see [direct replay](#direct-replay-of-the-7-december-witness). The 17,457,772-byte file has SHA-256 `be09685f8a0e3678cb28ef0d002c52eb3d86fd4ab7e07a07cb2fe7aef47b46c0`. Run from this material directory with Python 3.12. The first two checks need only the standard library.

~~~sh
python3 -I audit.py
python3 -I robust.py
~~~

The [independent audit](audit_output.txt) verifies the exact drift identity, the terminal jump and the positivity witnesses for all 143 blocks. It uses the complementary sphere elimination and integer square-root enclosures. This is a second implementation of the mathematics by the same contributor. External review is separate.

Obtain `task/check.py` under the access terms of the [OpenPhysics-Bench frontier release](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-rydberg3-exposure/tree/e96913f12cfb4ab43d8d80cad803d205ac5bdeef/task). Its SHA-256 is `a38b485c8cdf475a690e1cfa66ecf4b1f4af61e6ada39c84973dd72375a3e151`. Use a clean copy with the built-in records. The upstream program is not included here.

~~~sh
CHECKER=/path/to/task/check.py
python3 -I "$CHECKER" "$PWD/submission"
python3 -I negative.py "$CHECKER"
~~~

The [negative controls](negative_output.txt) check that increasing the numerator by one unit and separately deleting one block both cause rejection. They run on temporary copies.

## Direct replay of the 7 December witness

The [second exact certificate](replay-2026-12-07/certificate.json) matches the hash in the [7 December transcript](https://github.com/DTitovAI/physics-commons-research/blob/71702b5bd55a41e5dfeec3210516b2e32028329a/problem-73-rydberg/search/repeat-2026-12-07.txt). It is 17,448,878 bytes and its SHA-256 is `32360e7c292ed3fd26fe68512681bdefd162a4516b3a1a7d9e430497cb17b352`. It gives $496969767689273/140737488355328 = 3.531182583239975\ldots$. This is slightly weaker than the primary certificate in `submission/`. The repeat uses the same Gram support selected after exposure to the D21 summary. It provides a reproducibility check only.

From this directory, use the same `CHECKER` as above. Pass the two witness directories separately. The following commands verify the second file directly without running the numerical solver.

~~~sh
python3 -I -c 'import hashlib, pathlib, sys; p = pathlib.Path("replay-2026-12-07/certificate.json"); h = hashlib.sha256(p.read_bytes()).hexdigest(); print(h); sys.exit(h != "32360e7c292ed3fd26fe68512681bdefd162a4516b3a1a7d9e430497cb17b352")'
python3 -I audit.py replay-2026-12-07/certificate.json
python3 -I "$CHECKER" "$PWD/replay-2026-12-07"
~~~

The [exact audit output](search/repeat-audit.txt) records the drift identity, endpoint jump and positive residual margins for 143 blocks. The [local benchmark verdict](search/repeat-verdict.json) records L4 and 100 for this file. Neither test assesses eligibility under the source cutoff.

## Optional numerical search

The proof is the exact polynomial identity. The floating-point search can be skipped. To repeat it, use a working copy of `search/` with NumPy, SciPy and a C++17 compiler. The original search used Python 3.12, NumPy 2.3.5, SciPy 1.18.1 and a 64-bit Apple silicon Mac. Allow several GiB of memory.

~~~sh
cd search
c++ -O3 -ffast-math -std=c++17 -dynamiclib kernel.cpp -o kernel.dylib
VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 T=4 python3 -u rebuild.py
python3 -I "$CHECKER" "$PWD/reconstructed"
~~~

On Linux use `-fPIC -shared -pthread` in place of `-dynamiclib` and keep the output name `kernel.dylib`. The compiled routine forms the numerical Schur complement. The search works with several thousand moments, reserves a diagonal margin of $10^{-7}$, and converts the iterate at index 27 to exact field coefficients. Rounding, thread order and linear algebra libraries can change the last digits or the convergence. Audit a regenerated file in its own right. The archived witness has no dependency on this compiler or solver. See the [run transcript](search/numerical_run.txt), [work log](log.md) and [redacted activity history](trajectory.jsonl).

## Sources and scope

- [Zhao et al., version 2, 12 November 2026](https://arxiv.org/abs/2611.07388v2). Two-atom exposure theorem, occupation measures, symmetry reduction and sum-of-squares certificates. This is the methodological starting point. The three-sector support, optimization and exact witness were generated afresh.
- [Locher et al., Table II, arXiv:2512.00843v2](https://arxiv.org/pdf/2512.00843#page=23). The published numerical pulse value 3.947 provides context. A near-gate pulse does not prove an upper bound on the exact optimum.
- [OpenPhysics-Bench, Problem 73 release card](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-rydberg3-exposure) and [Physics Commons D21](https://openrsi.foundation/openrsi-physics/#D21). The card reports the earlier stationary certificate and its approximate value. [Ricardo Pinho's issue 61](https://github.com/OpenRSI-Foundation/physics-commons/issues/61) discusses the endpoint convention and a separate analytic comparison of 2.948465801415. These public descriptions were visible before the search. No coefficients, witness files, other agents' trajectories or solution code were retrieved from earlier solutions.
- [Dated source disclosures, support derivation and fresh search](provenance.md). Post-cutoff descriptions were seen before the search, including a sector phase combination. D21 set the numerical target and highlighted the stationary method. Issue 61 informed the endpoint convention. The note describes possible influence and the limits of what the fresh replay establishes.

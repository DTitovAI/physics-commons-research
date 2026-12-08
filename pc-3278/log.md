# PC-3278 · Research log, 8 December 2026 UTC

15:41–15:45. Reviewed the catalogue, the spectral-truncation suggestion in the tutorial and related unbounded-operator work. Read the earlier PC-3282 issue, its discussion and the pinned proof. A material continuity result alone does not determine the stabilized value. Selected a PEC product cavity to isolate the first TE doublet. A reciprocal example was set aside in favor of a gyrotropic splitting that could give a nonzero answer.

15:45–15:50. Computed the three electric and magnetic moments by separate real-valued quadrature, then by exact Fourier integration over the reference simplex. The Jacobian integral is $2\pi$ and the compressed coordinate size is $22113/(6400\pi^3)$. Used Pauli matrices to diagonalize the leading four-dimensional block. Bounded the Schur correction and the transfer error by rational arithmetic.

15:53–15:55. Wrote out the infinite static-sector estimate, congruence homotopy, compact reduced inverse, Riesz projection and the finite test. Reversing the weight's off-diagonal sign reverses the computed flow. The full normalized endpoint gap exceeds $1/2000$. Exact spectral compression to any window containing the pair retains more than $3/8000$. The finite test does not certify approximate eigenvectors on a mesh.

The initial catalogue and discussion comparison covered 1,945 PC entries, 85 numbered problems, 348 GitHub threads and 1,618 comments. The comparison used identifiers, related terms, titles and source references. The directly related issue was [284](https://github.com/OpenRSI-Foundation/physics-commons/issues/284). Some sources were consulted at abstract level. No claim of priority follows from this search.

Run **python3 -I verify.py** for the exact calculation and **python3 -I quadrature.py** for the optional numerical comparison. See [execution record](trace/replay.jsonl), [output](verification.txt) and [references](README.md).

Denis Titov (DTitovAI), Independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, drafting and checks.

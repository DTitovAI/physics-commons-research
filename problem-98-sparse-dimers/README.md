# Sparse triplet stability and a limit on separated-layer proofs

Denis Titov, independent researcher · Physics Commons Frontier Problem 98 · 5 December 2026

At the specified couplings `g=0.63, h=0.09`, every state supported on configurations whose connected triplet components each have at most seven dimers has energy at least the singlet-product energy plus **J/200 per component in expectation**. The number of disjoint components is unrestricted. A hypothetical lower-energy state must have positive probability for a connected group of at least eight. The proof enumerates every connected shape through size seven and verifies 3,156 distinct spin-matrix inequalities. [Statement and proof](proof.md) · [Complete component counts](cluster_verdict.jsonl)

At the same interlayer coupling, a proof that uses only positive operators confined to individual planes or individual dimer columns is impossible above **0.611885758159**. A positive decomposition at 0.63 therefore requires supports extending in both directions. This follows from compatible plane and column expectations constructed from explicit integer tensors. [Proof of the obstruction](separation.md) · [Rational enclosures](separation_verdict.json)

The full-space ground state at `g=0.63` remains open. The supplementary file for the official checker proves the unrestricted case at `g=12/25, h=9/100`; it returns **L3, 0/100** in this all-or-nothing task. It is a geometry and normalization control. The two target-coupling theorems are supplied for mathematical review. A previous issue reports a higher unrestricted coupling, approximately 0.58984. [Official control output](check_output.txt) · [Previous unrestricted claim](https://github.com/OpenRSI-Foundation/physics-commons/issues/95) · [Physics Commons task](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d)

## Reproduction

Run these commands in this directory with ordinary Python assertions enabled. The verified environment used Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, SymPy 1.14.0 and python-flint 0.9.0.

```sh
python -B verify_local.py
python -B verify_clusters.py weights.json
python -B verify_separation.py
python -B build_star.py rebuilt-certificate.json
cmp rebuilt-certificate.json submission/certificate.json
```

The first three outputs can be compared with `local_verdict.json`, `cluster_verdict.jsonl` and `separation_verdict.json`. Exact Gram tests and rational enclosures decide the inequalities. Floating-point Cholesky proposes candidate factors for some cases. The separability proof also tests the tensor contraction against a complete eight-spin state and the vertical block calculation against a complete four-spin density.

To reproduce the formal control, run `python -I /path/to/official/check.py submission` with the unmodified package obtained from OpenPhysics. The four translated six-spin operators have the form “central triplet projector, plus its two planar triangles, plus its upward vertical interaction”. Their sum is the full shifted Hamiltonian. The program uses its built-in records and exact small-matrix arithmetic. The original checker SHA-256 is `0b6c599ef2c73e0b7c3bafc3784f1567cceb27cf2847e93510babc1efa6d6183`. [OpenPhysics-Bench, OpenRSI Foundation (2026), official task package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ortho-dimer-3d/tree/1a9008d61a6a2537c1f6bd44849ba805c8b3852c)

For the optional discovery replay, run `python -B search/components.py 7 --alpha 1/2 --gap 1/100 --save base.json`, followed by `python -B search/cascade.py base.json regenerated-weights.json --target .21`. The resulting weight file reproduced byte for byte on the reference environment. The 4-by-24 plane witness was obtained by a two-site density-matrix renormalization group search with a maximum bond dimension of 48, followed by rounding to integers. Verification uses the provided tensor file and requires no optimization. [Discovery scripts](search) · [Research log](log.md) · [Redacted execution record](trajectory.jsonl)

## Literature and scope

Miyahara and Ueda studied the stacked orthogonal dimer model, including the interlayer coupling. Chen and Büttner established projector-based sufficient conditions in generalized three-dimensional models. Löw and Müller-Hartmann studied rigorous cluster bounds in the two-dimensional model. [Miyahara and Ueda](https://arxiv.org/abs/cond-mat/0004260) · [Chen and Büttner](https://arxiv.org/abs/cond-mat/0201003) · [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385)

Wang and Batista investigated variational multitriplon modes in two dimensions. Vlaar and Corboz computed a phase diagram with an interlayer coupling. The comparison located no earlier proof of the uniform seven-triplet-component inequality or the stated bound on positive decompositions by plane and column for this specific stack. The spin-one trial is a filtered valence-bond state; the certificates are evaluations of explicitly supplied tensors. [Wang and Batista](https://arxiv.org/abs/1802.09428) · [Vlaar and Corboz](https://arxiv.org/abs/2302.07894) · [Affleck, Kennedy, Lieb and Tasaki](https://journals.aps.org/prl/abstract/10.1103/PhysRevLett.59.799) · [Kim and coauthors](https://arxiv.org/abs/2005.10980)

Code and generated certificate data use the repository Apache-2.0 license. Text is offered under CC BY 4.0. The official task and checker are available from their publisher under their own terms.

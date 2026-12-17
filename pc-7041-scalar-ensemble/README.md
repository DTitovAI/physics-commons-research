# PC-7041 · Bound negative canonical gap with an exact KS ensemble

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7041) · Proposed full written counterexample under the semibounded-form and fixed-number ensemble convention. Independent mathematical review requested.

1. [Representation theorem and ordering](proof.md). A pure three-electron Coulomb ground density is reproduced by a single local scalar potential, possibly singular. Varying an occupation cap yields a comparison against all orbitals. The lowest spatial level is filled twice and the next is partly filled.
2. [Domain argument](domain.md). Analyticity and connectivity exclude a nodal surface. The integral form on its natural domain is closable and we use its closure.
3. [Binding and negative second difference](geometry.md). The main example is the known nine-proton geometry of [Jiang and Liu](https://hexagonmath.org/2612.01926v1). An alternative uses [Di Marino, Lewin and Nenna](https://arxiv.org/abs/2409.08632).

**Limits.** The comparison is $G<0=g$ for the canonical gap. This does not determine the sign of a potential jump when adjacent integers really are ensemble neighbors. No restriction to $L^{3/2}+L^\infty$ is claimed. Review of the form convention is essential.

Run the first two commands from this folder with Python 3.9 or newer. The third uses Lean 4.35.0 with Mathlib.

```sh
python3 -B check.py
python3 -B stress.py
lake env lean Bound.lean
```

[Exact discrete output](checks.txt) · [Lean report](lean-report.txt) · [Work log](log.md) · [Selected technical record](trace.jsonl) · [Hashes](SHA256SUMS)

Lean checks the endpoint inequality, a remainder calculation and the scalar spectral comparison. The analytic proof is written. The official package probe returned HTTP 401. No official checker run or formal solution is claimed.

# PC-3769 · Exact degeneracies and active barriers

Denis Titov · Independent researcher

[Public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3769) · [Periodic spacings and entropy theorem](proof.md) · [Construction at every requested filling](fillings.md)

For a fixed positive, reflection-symmetric set of off-diagonal moves, the proposed answer is a volume law if one picks an energy by multiplicity inside the specified window and samples uniformly on the complex unit sphere **at that energy**. A different orthonormal eigenbasis gives bounded mean entropy on the same component in the same window. The first result concerns exact eigenvectors. It uses no superposition across different energies. The second result is why a rule for degeneracies matters.

This is an existence and sufficient-condition result, including the periodic 4,5 example at 2/9 and families at every filling strictly between 1/5 and 1/4. General arrangements and couplings lifting the degeneracies are left open. Please check the local grammar, the locality of the mark and histogram measurements, and the reset argument in the extension.

## Verification

Run in this directory

```sh
python3 -B check.py
python3 -B stress.py
python3 -B ports.py
lean Block.lean
```

The first three checks use only the Python standard library, including [graph.py](graph.py). [check.py](check.py) implements the finite enumeration in the proof. [stress.py](stress.py) checks commutators with exact coefficients for all reflected weights in a small open chain and tests breaking the symmetry. [ports.py](ports.py) also runs the stress checks on import and checks 129 finite decompositions and a guarded chamber. See [checks.txt](checks.txt). [Block.lean](Block.lean) verifies the stated 27-word list's reversal pairs and allowed destinations for the nine internal windows by kernel computation, with a separate arithmetic cancellation identity. See [Lean report](lean-report.txt). The derivation of the list, the thermodynamic limit and the entropy argument require separate review.

The optional [modes.py](modes.py) uses NumPy for exploratory floating point diagnostics only. Its truncated iteration dimensions are not claims of invariant subspace dimensions. Its output helped locate the symmetric exit. [Technical record](trace.jsonl) contains selected UTC entries from searches, calculations, proof writing and tests. Earlier drafts and a failed auxiliary compilation precede the final versions. Personal paths are removed as marked. [Hashes](SHA256SUMS) identify the materials.

The official package was inaccessible (HTTP 401). These are written arguments for the public formulation, without a full Lean submission or an official score.

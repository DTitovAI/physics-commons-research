# Energies and local right factors for selected Dicke states

Denis Titov · Independent researcher

For any specified set of symmetric occupation states on a finite periodic chain, the energy image of every range-r Hermitian interaction is realized by diagonal, translation-invariant word potentials. The proof gives the exact image, constructs representatives and tests whether a specified remainder admits right factors of a chosen range. A centered one-site number sum needs a term on all N sites in any such factorization. [Written proof](proof.md)

## Reproducing the checks

With Python 3 and SymPy available, run the following commands in this directory.

```sh
python3 verify.py
python3 crosscheck.py
```

The first checks composition moments by enumeration and tests the feasible Bernstein indices. The second independently builds full physical operators on short chains, compares their energy images and checks a returned factorization directly. The functions `energy_space(selection, r)` and `solve_factors(n, d, selection, k, remainder)` implement the constructions. The columns of the returned energy matrix span its image and may be dependent. A term in the remainder has the form (starting site, number of sites, matrix), with zero-based site indices. [Energy calculation](verify.py) · [Right-factor calculation](factors.py) · [Exact verification](verification.json) · [Independent implementation checks](crosscheck.json)

In a Lean 4.35.0 Mathlib environment, `lake env lean Support.lean` checks the two auxiliary arithmetic lemmas in the support obstruction. The full proof is written mathematics. The official comparator targets the even-occupation theorem previously solved by Jing-Hong Han. Running its wrapper on a submission containing the written proof and the two support lemmas produced no score. [Lean lemmas](Support.lean) · [Official output](check_output.txt) · [Earlier registered result](https://github.com/OpenRSI-Foundation/physics-commons/issues/278) · [Pinned task package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/915e1d190a1902739601a79d43a715ecf02ad283/tasks/PC-003778)

To test all Hermitian range-r annihilators of one selection at once, call `all_annihilators_factor(n, d, selection, r, k)`. A failing test returns a counterexample by its short-range terms and a positive squared residual. [All-operator test](all_factors.py)

The source and verification records include timestamped public queries and local command outputs. Python scripts use exact rational or symbolic arithmetic. [Source record](trace/sources.jsonl) · [Verification record](trace/verification.jsonl)

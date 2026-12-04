# Lower bounds for the square Hubbard encoding cost

For every open square of side $L\ge6$, the spinful Hubbard Hamiltonian has total Pauli weight at least $30L^2-40L-12$ under any faithful Majorana-to-Pauli encoding on exactly $2L^2$ qubits. The bound covers encodings that mix spins and arbitrary output Clifford transformations. The first version also gives $28L^2-32L-20$ for $L\ge5$. [Strengthened proof](spin_cut_bound.md) · [First proof](proof.md)

| Side | Soga's lower bound | First version | Strengthened lower bound | Example encoding cost | Checker reference |
|---:|---:|---:|---:|---:|---:|
| 8 | 1110 | 1516 | **1588** | 2118 | 2127 |
| 16 | 4694 | 6636 | **7028** | 10176 | 10336 |

The contribution is the lower bound. The checker assigned the two example encodings milestone L3 and score 33.1099. Public constructions attain smaller costs, including 2108 and 10058 reported for the Carbon run. The exact optima are open. [Problem 5](https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost) · [Unrestricted lower-bound comparison and Carbon costs](https://github.com/OpenRSI-Foundation/physics-commons/issues/135)

## Proof and independent checks

The strengthened proof chooses one Majorana terminal per spin at each retained interior site. A rank argument and a cut bound of twelve per spin force an additional contribution above the first ten units of axis cost. Across the two benchmark sizes the flow calculation checks 55,170 pairs of terminals against fixed pairs of anchors. An exact mask enumeration tests the same cut bound independently. [Derivation](spin_cut_bound.md) · [Flow and enumeration checks](spin_cut_checks.json)

The first proof counts the nontrivial Pauli axes of all physical qubits. Each Hamiltonian term contributes to two axes per qubit in its support. A bipartite relabelling converts each axis cost to a sum of four square-grid cuts and an on-site mismatch penalty. The low-cost masks lie in small subspaces plus at most eight exceptional axes. [First derivation](proof.md)

The verification program enumerates masks through cost eleven up to the two global spin complements. It counts 37,493 classes at side eight and 268,405 at side sixteen. At each threshold it computes the symplectic rank and dimension of the span of the non-singleton classes. The resulting bounds agree with the proof. Two independent enumerations of square-grid cuts through size four agree at both official sizes. Small lattices provide direct exhaustive controls. [Verification program](verify_bound.py) · [Exact counts and checks](verification.json)

The finite encodings start from a ternary tree for each spin. An interval dynamic program minimizes the sum of weighted path lengths for each tested ordering of the terminals. An unused terminal of the first tree supplies the parity factor for the second spin. Permutation search and two-qubit Clifford transvections refine the examples. The files under `submission/` contain the resulting Majorana strings. [Generator](build_examples.py) · [Official local checker output](check_output.txt)

## Reproduction

For the strengthened result, run the following command from this directory with Python 3.10 or later, NumPy and SciPy. The recorded run used Python 3.12.14, NumPy 2.3.5 and SciPy 1.18.1.

~~~sh
python3 verify_spin_cuts.py
~~~

For the original threshold count, run

```sh
python3 verify_bound.py
```

To regenerate the example encodings in a separate directory, use NumPy. The recorded run used Python 3.12.14 and NumPy 2.3.5.

```sh
python3 build_examples.py /tmp/hubbard-examples
python3 verify_bound.py --submission /tmp/hubbard-examples
diff -r submission /tmp/hubbard-examples
```

To reproduce the official verdict, obtain the official problem package through the dataset access page and run the checker on the supplied files. Its Git blob identifier at verification was `3b06f313a906940aefee8f8cd3fd9cda81890b5e`. The record identifier printed by the checker was `649e7db404ac`. [Official problem package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/hubbard-encoding-cost)

```sh
python3 -I /path/to/tasks/hubbard-encoding-cost/tests/check.py submission
```

## Literature and scope of the comparison

- Jiang, Kalev, Mruczkiewicz and Neven give the ternary-tree representation and a lower bound for individual Majorana operators. The Hubbard objective sums weights of specified bilinear and quartic products. [Quantum 4, 276](https://arxiv.org/abs/1910.10746)
- Chiew and Strelchuk optimize the site ordering of the Jordan–Wigner transformation for square lattices. [Quantum 7, 1145](https://arxiv.org/abs/2110.12792)
- Yang, Wu, Yang, Wu and Liu give numerical Hubbard encodings by randomized subsystem descent. [October 2026 revision](https://arxiv.org/abs/2604.17630v2)
- Soga gives an exact weight-one term count and the resulting unrestricted cost lower bounds 1110 and 4694. Ivory gives stronger numerical lower bounds in the spin-separated ternary-tree class. Hernandez and Ivory report finite constructions. These public submissions and their discussion were consulted for comparison and attribution. [Soga, issue 135](https://github.com/OpenRSI-Foundation/physics-commons/issues/135) · [Ivory, scope clarification](https://github.com/OpenRSI-Foundation/physics-commons/issues/43#issuecomment-7407628621) · [Hernandez, issue 41](https://github.com/OpenRSI-Foundation/physics-commons/issues/41)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted the derivation, implementation, literature search and drafting. The proofs, generators and witnesses here were produced independently. No third-party optimizer or mapping files were imported.

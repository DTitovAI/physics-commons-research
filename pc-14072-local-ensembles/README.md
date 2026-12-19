# Local ensembles, symmetry restoration and dephasing scales in a Kac ring

A partial result for [PC-14072](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14072). Use fixed $0<\alpha<1$, the periodic row-sum normalization and a symmetry-preserving canonical comparison at matched finite-size energy.

* [Main proof](proof.md). For specific ordered product states at nonzero field, the local diagonal limit agrees with the symmetric Gibbs mixture outside an at most countable set of field ratios. The signed plateau differs. Parity-even predictions hold without the exception. The proof also treats axial preparations in a specified range.
* [Zero field](zero.md). For all homogeneous products the diagonal limit is computed and compared with Gibbs. Equation (8) is a necessary and sufficient condition for dephasing in an averaged squared trace norm on any fixed window.
* [Comparison and internal tests](review.md), [development notes](log.md) and [selected technical record](trace.jsonl).

Run **python3 -B check.py** with assertions enabled and NumPy installed. [Code](check.py) and [example output](checks.txt) are included. The tests used Python 3.12 and NumPy 2.3.5. They exercise finite-size identities and examples. The limiting claims rely on the written proofs. Please check them independently.

A generic pure product precessing at nonzero field need not satisfy the saturation conditions of the proof. The question for general quenches, including the chaotic regime, remains open.

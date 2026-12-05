# A resource lower bound for the two open ququart QMDS cells

An eight-ququart absolutely maximally entangled state, if it exists, requires **binary stabilizer rank at least three** and **binary stabilizer nullity at least three**. This holds after any local choice of basis identifying each ququart with two qubits. The first assertion excludes arbitrary coherent combinations of two stabilizer states, including orthogonal pairs and states with no useful common Pauli stabilizers. The second excludes arbitrary logical states in a stabilizer code encoding at most two qubits. The conclusions also apply to the maximally entangled encoding state of a pure dimension-four, distance-four code on seven ququarts. [Proof](proof.md)

There is a quantitative separation. A pure state of nullity at most two has a four-party marginal at trace distance at least $1/6$ from maximally mixed. A rank-at-most-two pure state has one at distance at least $1/(2\sqrt{65537})$. The proof combines the published additive nonexistence result of Ball, Moreno and Simoens with a sharp two-qubit Pauli lemma, an exhaustive finite geometric certificate and a symplectic normal form for arbitrary stabilizer pairs. Distances use $\tfrac12\|\cdot\|_1$. The unrestricted seven- and eight-party cases remain open. [Ball, Moreno and Simoens](https://arxiv.org/abs/2401.06618) · [Comparison with a distinct quadratic-phase exclusion](https://zenodo.org/records/24628490)

In a unitary preparation on the 16 binary qubits from a stabilizer input, at least **five non-Clifford Pauli rotations** are necessary, even at arbitrary angles and with unlimited Clifford gates. Any single Clifford encoding of a product of arbitrary pure one- and two-qubit blocks is also excluded. The at-most-three-rotation class has a marginal at trace distance at least $1/(6\sqrt3)$. [Product bound and rotation normal form](rotation-obstruction.md) · [Single-parity lemma and five-rotation lower bound](single-parity.md)

## What the official checker verifies

The PC-860 verifier accepts encoding tensors and checks their erasure marginals. We include an independently generated length-six control with $K=16$ and distance three. Its level A, L2, score 6 reproduces the known constructive record. It does not assign a milestone to the new exclusion theorem. [Official verdict](checker-result.json) · [Tensor](submission/code.json) · [Official package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/d27b2359ba5cd1c8291485ee6e480ddabbf9a15a/tasks/PC-000860)

The control uses the eight-vertex symmetric adjacency matrix over $\mathbb F_4$ in the generator. Its amplitudes are $(-1)^{\mathrm{Tr}_{4/2}\sum_{i<j}G_{ij}x_i x_j}$. Designate two vertices logical. For every cut formed from these and two physical vertices, its cross matrix is invertible. Row orthogonality then follows by summing a nontrivial additive character over the complementary digits. A deterministic search with seed 860 found the matrix on its 1,360th candidate. The checker separately verifies all 15 Gram matrices in integers. [Generator](make_control.py) · [Known length-six case and propagation](https://arxiv.org/abs/1907.07733)

## Reproduction

Run the following with Python 3 and NumPy. The first program enumerates the complete family of minimal edge blockers of $K_6$, then tests the sharp two-qubit witness and canonical stabilizer pairs. Its enumeration uses exact integers. The additional statevector examples use floating point. The second program regenerates the submitted control using only the standard library.

~~~sh
python verify_obstruction.py
python make_control.py
python verify_rotation_form.py
python verify_parity_group.py
~~~

For the official run, point the original checker with its records at the submission directory. The mathematical proof addresses both equivalent open cells, and accompanies this single PC-860 submission. [Verification results](verification.json) · [Execution history](trajectory.jsonl)

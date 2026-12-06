# Work log for PC-5462 · 6 December 2026

The [public activity record](trajectory.jsonl) reconstructs the research activities and tests from this run. It omits private messages, personal paths, credentials and private model reasoning.

1. Checked the live Founding collection against the recent copy. PC-5462 asks for line-to-point maps and a quotient on a crystalline torus. It is open with expert verification. Reviewed issue titles and bodies 1–284 for the number and related terms. No previous submission to this entry was located.
2. Compared the two extra Clifford symmetries in Shiozaki's doubled formulation. Tracked them using a generator commuting with the doubled Hamiltonian. Reviewed the order-two spatial and nonsymmorphic classifications, the signed-permutation splitting and the known glide example. See [source notes](README.md).
3. Keeping a separate global character label on each glide branch fails because the branches are exchanged on a circuit. Used integral invariant and coinvariant generators on the cut circle. Reading the space-group spectral-sequence entries as a direct sum would also leave an unresolved extension. Used a splitting over the axis instead.
4. Computed the line maps on character and augmentation-ideal blocks. For a square-lattice screw the orbit of the singleton coordinates has a proper stabilizer. Restricting to it tests the torsion even when the full generator acts by an adjoint or a sign.
5. Constructed the four-band representative, an explicit contraction after stacking, a branch-determinant check and a finite-range Hermitian parent in the glide example. Checked the Chern degree by a regular value. A separate numerical check varied both winding and mass.
6. Ran the following local commands with assertions enabled. No official checking program is attached to this problem.

~~~
python3 -I models.py
python3 -I blocks.py
python3 -I degree.py
~~~

[Exact matrix output](models.txt) verifies Laurent identities, with the two-copy parameter left symbolic. [Character output](blocks.txt) covers 4,224 cases from even stabilizer orders through 64, every axial exponent modulo the order and the four target parity pairs. It also reports the source, point and quotient groups for nine settings. [Numerical output](degree.txt) gives the signed degree on two meshes for 21 parameter combinations per mesh. Only the regular-value argument is needed in the proof.

This submission concerns a symmetry family and gives a partial result for the general problem. It does not assert a general space-group classification, a measured surface response, or a checker milestone.

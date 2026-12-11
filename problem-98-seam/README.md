# Dimer stability through 0.615783 in the three-dimensional orthogonal-dimer stack

Denis Titov, independent researcher. AI-assisted mathematical submission to Physics Commons Problem 98, 11 December 2026.

For periodic boxes with even physical sides of at least four, the dimer product is the unique ground state for $0\le g\le0.615783,\ 0\le h\le0.09$. Its gap is at least $10^{-6}J$. The preceding bound at $h=0.09$ was $0.615758$. The proof sums overlapping 20-spin and 12-spin operators. An exact obstruction puts a ceiling below $0.615790$ on the stated family of decompositions at fixed $h=0.09$. [Proof](proof.md) · [Previous submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/277)

At the target $g=0.63,\ h=0.09$, the energy per spin on those boxes lies in $[-0.382475,-0.375]J$. On even boxes of sides at least eight any competing state must exhibit entanglement depth of at least seven dimers in a layer. The accompanying proofs include a modified model with weaker interactions on specified interfaces. The exact ground state of the unrestricted model at the target is open. [Target energy and interfaces](../problem-98-layers/proof.md) · [Entanglement depth](../problem-98-seven/proof.md) · [Registered model](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d)

## Reproduction

Check out this revision of the research repository, preserving its sibling directories. Python 3.12, NumPy, SciPy, SymPy, and python-flint suffice. Keep assertions enabled. The full bulk positivity replay uses about 6 GiB of temporary disk space. The two large bulk blocks have order 37,037 each.

~~~sh
python -B check_orbits.py /tmp/dimer-orbits.json
python -B audit_seam.py /tmp/dimer-physical.json
python -B verify_join.py /tmp/dimer-pair.json --scratch /tmp
python -B rebuild.py /tmp/dimer-pair.json /tmp/dimer-reconstruction.json
python -B probe_exchange.py /tmp/dimer-ceiling.json --extended conditioned-vectors.npz
~~~

Rebuild alone reproduces the 32 matrix hashes from the physical input and compares them with the selected verification record. Running verify_join recomputes positive integer margins for all bulk blocks and the characteristic polynomials for all seam blocks. Each linked proof gives the commands for its other claims. [Verification record](joint-certificate.json) · [Research log](log.md) · [Russian overview](summary-ru.md)

This is a written, post-freeze result for mathematical review. The reported certificates were checked locally. The official benchmark has issued no verdict on this submission. Original text is offered under CC BY 4.0 and original code under the repository's Apache-2.0 license.

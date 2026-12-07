# PC-90006 · Exact and unique optimum for LBM-D3-M9-R6-Q150

The [proof](proof.md) gives an attainable interval from 1 to the real root of a cubic, approximately 3.85977858363. The unique optimal support uses 145 velocities in 13 shells. The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/286) gave a 147-velocity example with floor score 3.49565007. Our floor score is **3.85977858**.

The [author's checker](https://github.com/xallace/physics-commons-p4/blob/c2a8c7d2c108f3358010d2a5027c9baceb7c63fc/check.py) checks the construction. Its [output](check_output.txt) does not certify global optimality. That part uses an additional exhaustive certificate, with both the proof and the checking code in this folder.

## Replay

From this folder, with standard Python 3.9+ and assertions enabled, run

```sh
python3 -B attain.py
python3 -I verify.py
python3 -I audit.py
```

The first command checks the full attained interval by rational polynomial arithmetic. The second checks the global upper bound and uniqueness. The third checks the same upper certificates using an independent implementation. See [attainment](attainment.log), [primary replay](verification.log) and [second replay](audit.log). No optimization package, randomness, unverified LP status or network access is required for these checks.

For the original lower-bound test, obtain check.py at the linked commit, SHA-256 88b3994533bf1625ef71cdc4022e4a20fc51c9d98355acc8d75998cb4ff53794. Run

```sh
python3 -I /path/to/check.py submission/submission.json
```

## Rebuilding the search

Optional [generate.py](generate.py) generates the 12 compressed data files. It uses the SciPy-bundled HiGHS interface. Our discovery environment used CPython 3.12.14, NumPy 2.3.5, SciPy 1.18.1 and HiGHS 1.12.0. Use an empty working directory and run the script via its absolute path. A single argument 0 through 11 selects one box. It skips existing files. Solver paths can vary by release. A valid tree needs only the integer checks in verify.py. The [technical record](trace/README.md) includes a second generation and comparison of all uncompressed hashes.

## Sources and scope

- [Walter Lehn, problem and verifier specification](https://github.com/OpenRSI-Foundation/physics-commons/issues/286). The first univariate obstruction and the 11 moment rows are from this proposal.
- [Lehn, baseline certificate](https://github.com/xallace/physics-commons-p4/blob/c2a8c7d2c108f3358010d2a5027c9baceb7c63fc/record_submission.json).
- [Spiller and Dünweg, Semi-automatic construction of Lattice Boltzmann models](https://arxiv.org/abs/2004.03509), background on temperature-dependent linear moment constraints.

This result concerns one exact finite optimization problem. It does not make a claim about the best physical simulation method outside these constraints. See [log](log.md) for provenance and limitations.

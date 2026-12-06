# Search history, sources and reproducibility

This is a research record. All rigorous checks start from pinned rational data or integer vectors. The numerical optimizer can take a different path under a different BLAS, thread schedule or eigenvalue tie.

## Inputs and chronology

This work builds on the same contributor's [seven-triplet result](https://github.com/OpenRSI-Foundation/physics-commons/issues/239), [planar-face tests and 20-spin geometry](https://github.com/OpenRSI-Foundation/physics-commons/issues/244), [vertical-star and narrow-stack estimates](https://github.com/OpenRSI-Foundation/physics-commons/issues/257) and [correlation and count estimates](https://github.com/OpenRSI-Foundation/physics-commons/issues/264). The immediate starting point is [this pinned tree](https://github.com/DTitovAI/physics-commons-research/tree/7898b50e1451bf6cb6c2533ba6a382213bd04507/problem-98-correlations). In particular the $4\times4\times L_z$ target result has a restricted cross section. The present all-box interval and the vertical-face test have no aspect-ratio restriction.

The formulation and target values were known from Physics Commons and OpenPhysics-Bench. The numerical searches use the physical operators and previously published guide vectors. No reference solution, private review output or withheld test vectors enter the optimization. The benchmark checker was run separately on the final explicit files and a previous small control. Only original code, coefficients, observations and verifier outputs are included.

* [Ueda and Miyahara](https://arxiv.org/abs/cond-mat/9904014) introduced a family of orthogonal-dimer models including the three-dimensional setting. [Chen and Büttner](https://arxiv.org/abs/cond-mat/0201003) gave rigorous projection-operator conditions for a generalized model.
* [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385) used finite clusters to obtain bounds in the planar model. The [public planar certificate](https://github.com/05oz/certify/blob/main/ssm/note.md) and [earlier Physics Commons discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/95) were known before this continuation.
* [Vlaar and Corboz](https://arxiv.org/abs/2302.07894) studied weak interlayer exchange using tensor networks. Their numerical phase information supplies context, with no use as a rigorous inequality.

We did not locate the two estimates in the main note, the joint occupation bounds, or this finite-dimensional obstruction in the sources examined. That review is limited and does not establish priority. No conclusion about the exact transition point is drawn from the certificate threshold.

## How proposals were obtained

The two calculations share the nine-dimer geometry of the previous unrestricted proof. Both redistribute products of spectator triplet projectors with spin exchanges within their symmetry orbits. The previous set of 21 exchange edges yielded 141 independent directions for symmetrized pair products after cancelling orbit sums. The enlarged calculation uses 47 edges and 743 such directions. Numerical minimum-eigenvector cuts guide a regularized optimization. The frozen guide for the unrestricted certificate is an arithmetic mean of four saved iterates. The later best estimate from the active cuts was not taken as a rigorous endpoint.

For the second search we fixed the target coupling and placed a penalty on the mean of the two available vertical faces. It is important that the translation sum is $W/2$ because the dimer lattice has two vertical orientations per anchor. The largest trial coefficient was rounded down to give a robust margin before exact verification. After verification we used a small nonuniform share on the three conserved occupations. That final step uses the integer row margins alone.

The two main computations used Python, NumPy, SciPy, Clarabel, numerical BLAS and a C++ sparse contraction routine. The archived integer matrices are specified by their generating data and hashes. The [verification instructions](README.md#reproduction) need no optimization run or C++ compilation.

## Optional proposal search

Run from this directory. Use a dedicated scratch directory that you control. The optional search writes and loads local binary caches. Do not load caches supplied by third parties. The central cache can take about 10 GB. The retained guides suffice to reconstruct the final rational inputs directly.

```sh
s=$(mktemp -d)
export PYTHONPATH=../problem-98-correlations
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
c++ -O3 -std=c++17 -ffast-math -fPIC -shared "$PYTHONPATH/contract.cc" -o "$s/contract.so"
python -B "$PYTHONPATH/pencil.py" "$s/cache"
python -B bridges.py "$s" "$s/full.gz" --iters 560
python -B mix_guides.py "$s/m399.gz" "$s/full-249.gz" "$s/full-299.gz" "$s/full-349.gz" "$s/full-399.gz"
python -B motifs.py "$s" "$s/walls.gz" --mode walls --charge .32 --iters 180
python -B motifs.py "$s" "$s/wgood.gz" --snap "$s/walls.gz" --iters 145 --nu 80 --steps 72 --limit 172
```

The [recorded snapshots](starts) have the actual best-iterate numbers 248, 297, 348 and 389 in the bulk case. The vertical continuation started from best iterate 177 and retained iterate 144 of the next run. The following smaller commands regenerate the proof inputs with no matrix caches. `review.py` also compares the regenerated bytes.

```sh
python -B pin.py bulk/guide.json.gz "$s/bulk" 63/500000
python -B pin.py walls/guide.json.gz "$s/walls" 9/5000
```

The [23-spin investigation](seam.md) used two additional tests. For a negative witness, a cutting-plane linear program proposed a finite mixture, followed by rational row reduction over the integers and fractions using python-flint. For a proposed positive combination we rounded the affine coefficients to a common denominator and repeated the matrix tests by integer residuals. In an exploratory four-dimer calculation the two exchanges odd under a change of the spectator side initially had the wrong sign. That trial was discarded. The corrected signs were checked on the full physical Pauli sums before accepting the witness. These exploratory calculations have no effect on either 20-spin certificate.

The raw bulk certificate gave 0.615706 using interpolation from zero planar coupling. Recovering the passive triplet shares from the integer residuals gave 0.615708 with the same interpolation. A final eight-spin angular momentum bound at planar coupling 0.045 raises this to 0.615710. These last two steps use the identical 32 integer matrices. We serialized each version separately for the benchmark size check.

For the simultaneous measurement estimate a numerical constrained minimization (SciPy SLSQP) proposed angles indexed by the difference of face counts. We rounded the tangents of their half-angles on a grid of one millionth, then verified every resulting rational inequality with a slightly reduced coefficient on the mean count. Only the [integer list](switch.json) is used in the [finite proof](switch.md).

To fix the planar exchange at 0.63, we revisited the paired fragment of #264. All ten dimers are complete. The even number of zero-magnetization factors allows twice the conservative per-row credit. The third passive bit alone supports a charge of 28027 per billion. The [commands](README.md#reproduction) include the separate replay and the old and new numerical bounds are compared in the main note.

The eight-template search with all 51 signed terms did not produce a certified obstruction. No feasibility or infeasibility conclusion is drawn for that larger family. The [chronological record](trajectory.jsonl) lists the selected trials, unsuccessful checks and exact replays. A separate diagnostic on 64 small periodic boxes found two incoming tips and four planar and eight vertical incident faces per dimer, counting marked faces with multiplicity.

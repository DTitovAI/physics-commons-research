# Problem 98 research log

6 December 2026. Denis Titov, independent researcher, using autonomous OpenAI Codex (GPT-6). All couplings below are relative to the strong dimer exchange. [Main proof](README.md) · [Signed-count proof](counts.md) · [Redacted activity record](trajectory.jsonl)

## Sources and starting data

[Ueda and Miyahara](https://arxiv.org/abs/cond-mat/9904014) describe three-dimensional extensions with an exact dimer state. [Chen and Büttner](https://arxiv.org/abs/cond-mat/0201003) use local positive operators for generalized three-dimensional dimer models. [Vlaar and Corboz](https://arxiv.org/abs/2302.07894) study weakly coupled layers with tensor networks. For planar context we checked [Löw and Müller-Hartmann](https://arxiv.org/abs/cond-mat/0104385) and the [recent planar certificate](https://github.com/05oz/certify/blob/main/ssm/note.md). We found no proof of the present simultaneous all-box bounds or the signed-count result in these sources. The literature search is not a proof of priority.

The comparison and conditional-operator idea in [issue 95](https://github.com/OpenRSI-Foundation/physics-commons/issues/95) were known before this run. Our earlier work covered [connected components of up to seven triplets](https://github.com/OpenRSI-Foundation/physics-commons/issues/239), [unrestricted stability through 0.612047](https://github.com/OpenRSI-Foundation/physics-commons/issues/244) and [0.613347 together with the exact target on a four-by-four tube](https://github.com/OpenRSI-Foundation/physics-commons/issues/257). Those materials supplied the dimer geometry, earlier coefficients, conditional-exchange representation and integer Gram verifier. The signed-count argument extends our [earlier three-count proof](../problem-98-continuation/three-sectors.md).

We used the public [Physics Commons task](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d) and the authorized [OpenPhysics-Bench package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-ortho-dimer-3d) for the model, target, format and separate benchmark test. This is a continuation using known public results. The benchmark checker and dataset files are external to the repository.

## Search and verification

1. Rebuilt the conditional exchange matrices of the previous 20-spin fragment. Kept a bundle of Rayleigh inequalities in a proximal optimization and used Clarabel for the small dual subproblems. A first rational proof reached $g=0.614515$ at $h=0.09$. A simultaneous numerical search over a plane and a two-layer fragment with 567 shared classes reached a trial near $0.61469$. A search using an eigenstate commutator on the 18-spin fragment gave a negative trial floor near $-0.03073$ at the physical target. Neither of the latter two trials is used as a proof.
2. Added symmetry-matched differences of symmetrized products of physical exchanges. The retained bulk proposal at iteration 599 uses 5,890 conditional differences plus an expanded parent. A separate search at the target optimized the energy per dimer rather than the triplet coefficient. For the plane, a one-sided neighbor and two vertical neighbors, the retained iterations are 457, 525 and 252. In the two-neighbor search, the two reflections of the one-sided proposal supplied initial weights. The final 23,343 conditional differences were optimized jointly.
3. Split each planar interaction into its occupation-preserving and occupation-changing parts. A trial on the one-sided fragment at multiplier 0.94 had a negative numerical floor. The successful certificates use 0.924 on the one-sided fragment and 0.952 on the two-layer fragment. The latter uses eight complete planar dimer pairs to restore the required diagonal part. For both fragments the exact Pauli sum is checked. The signed-count argument then applies to the physical model at both target couplings.
4. Rounded differences within each orbit on a grid of $10^{-8}$, taking one compensating coefficient to make the orbit total vanish exactly. The physical parent has its rational coefficients fixed separately. All seven pairs of files regenerate byte-for-byte from the archived guides. The eigenvalue estimates played no part in accepting a sign. Every signed matrix was rebuilt and checked with integer residuals. The reports record the two parities separately, the matrix identifiers and the elapsed time and memory of the process for each fragment.
5. Used a fresh copy of the materials to test regeneration, independent two-dimer spin identities, signed-count increments, finite torus bonds, singlet columns, rejection of corrupted inputs and a full replay of the planar certificate. The separate [matrix reconstruction](matrices.py) compares every integer matrix against the report. The [public verifier](replay.py) recomputes each of the seven certificates. The [benchmark output](check_output.txt) records a file-size rejection on the complete explicit input for the general-box bound and the L3 verdict on the earlier small control. Neither a full solution nor an automatic benchmark pass is claimed for the new bound.

6. Tested affine combinations of six fixed two-layer redistributions with their images in a reflected 23-spin patch. A smaller projection leaving 13 spins active did not provide a separation. Retaining the whole 15-spin lower support produced a rational separating ensemble. The six expectation values agree exactly and are negative. This rules out the stated family of local constructions at the target. [Local obstruction](README.md#what-fails-at-the-target)

## Numerical search reproduction

The exact checks start with the supplied rational data. Regeneration of the rational data from the selected numerical iterates uses `python -B coordinates.py`. It needs neither large caches nor a C++ compiler. To explore the search itself, create a new private scratch directory and build these optional numerical caches. They may occupy several gigabytes. Load only caches generated locally by these commands.

```sh
S=$(mktemp -d)
c++ -O3 -std=c++17 -ffast-math -fPIC -shared contract.cc -o "$S/contract.so"
python -B pencil.py "$S/cache"
python -B prepare_layers.py "$S" planar-target weak-layer-target
mkdir -p "$S/mirror"
cp exploration/mirror/parent.json exploration/mirror/seed.gz "$S/mirror/"
python -B pencil.py "$S/mirror" --parent "$S/mirror/parent.json" --seed "$S/mirror/seed.gz"
```

These are search commands for the retained families. The paths on the right-hand side of each command point to the published starting coordinates. Floating-point searches may select different iterates on other platforms. The `guide.json.gz` in each folder fixes the particular iterate that was rounded for the proof.

```sh
python -B extend.py "$S" "$S/bulk.gz" cache --seed bulk/seed.json.gz --kind native --iters 740 --nu 55 --steps 48 --limit 205 --qscale 1.1
python -B extend.py "$S" "$S/plane.gz" planar-target --kind native --iters 460 --nu 45 --resume exploration/flatonly.gz --qscale 2.0
python -B refine.py "$S" exploration/eh.gz "$S/side.gz" .039 --iters 540 --nu 22 --steps 66 --limit 198
python -B refine.py "$S" exploration/pair-199.gz "$S/paired.gz" .0415 --seed exploration/mseed.gz --nu 34 --steps 48 --iters 265 --limit 166
python -B lock.py "$S" exploration/rho.gz "$S/damped.gz" --rho .924 --nu 21 --iters 480 --limit 168 --steps 54
python -B dense_lock.py "$S" bulk/guide.json.gz "$S/nine.gz" --seed bulk/seed.json.gz --rho .952 --iters 330 --limit 184 --steps 44
python -B trial_energy.py "$S" bulk/guide.json.gz bulk/seed.json.gz "$S/energy.gz"
```

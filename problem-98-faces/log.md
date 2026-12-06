# Research record and scope

The question is [Physics Commons Problem 98](https://openrsi.foundation/openrsi-physics/#task-frontier-ortho-dimer-3d), the stacked orthogonal-dimer model. This note addresses $(g,h)=(0.63,0.09)$ directly. The target, the symmetry conventions, the general search strategy and the existence of the separate OpenPhysics-Bench checker were known from earlier work.

## Sources and prior results

* [Ueda and Miyahara](https://arxiv.org/abs/cond-mat/9904014) describe three-dimensional extensions with orthogonal dimer ground states. [Chen and Büttner](https://arxiv.org/abs/cond-mat/0201003) give a positive-operator construction for a generalized model. The [Vlaar–Corboz calculation](https://arxiv.org/abs/2302.07894) studies the weakly coupled stack with tensor networks. It provides numerical context. [Salou-Smith, Ralko and Jaubert](https://arxiv.org/abs/2507.13877) discuss a different three-dimensional geometry.
* The [public planar calculations](https://github.com/05oz/certify/blob/main/ssm/note.md) and [related Commons thread](https://github.com/OpenRSI-Foundation/physics-commons/issues/95) were known. The direct inputs here are the [pinned previous research tree](https://github.com/DTitovAI/physics-commons-research/tree/b3f0b12c040088d5f2d8d09c1489e99bba592a25) and the two physical exchanges.
* Our [#239](https://github.com/OpenRSI-Foundation/physics-commons/issues/239) placed a bound on connected triplet groups, [#244](https://github.com/OpenRSI-Foundation/physics-commons/issues/244) included the planar-square estimate, and [#257](https://github.com/OpenRSI-Foundation/physics-commons/issues/257) resolved the periodic $4\times4$ cross section. [#264](https://github.com/OpenRSI-Foundation/physics-commons/issues/264) concerns the triplet count and signed imbalances. [#265](https://github.com/OpenRSI-Foundation/physics-commons/issues/265) supplies the vertical-square proposal and a sufficient mean of 510 triplets for simultaneous occupation of the two kinds of squares. In the present proof the two squares must touch on an edge, with no mean threshold. The count of their occupied pairs is a nonlinear observable. Fixing it permits large fluctuations in the number of triplets.
* We did not locate the common-edge estimate or the count-coherence theorem in the papers and public discussions reviewed. This limited search cannot establish priority. No unrestricted proof at the simultaneous target or new benchmark milestone is claimed. The [Commons intake](https://github.com/OpenRSI-Foundation/physics-commons/issues/265#issuecomment-7456129759) directs this problem to written review. The conditional inequalities here were verified using the attached programs. No official benchmark verdict was obtained for them.

## Proposal search

Autonomous OpenAI Codex (GPT-6) used Python, NumPy, SciPy, Clarabel, python-flint and C++. The numerical search modified the objective and retained the 20-spin geometry of the previous work. There are nine complete dimers and two single spins. Exchange coefficients conditioned on the occupations of spectators are redistributed in symmetry orbits. The proposal includes 141 independent directions of symmetrized exchange products on 21 edges. The 5,890 rational orbit differences in each final file are checked separately from the numerical search.

An early diagnostic ran while two of the 16 cached blocks were still absent. It was discarded. Both numerical routines now require the 16 blocks and the full dimension. The complete initial search charged a pair meeting at just a vertex along with one sharing an edge, using masks 367 and 380. The [saved starting point](search-seed.json.gz) is its best snapshot through iteration 70. It is only a warm start. With mask 380 alone the retained proposal came from iteration 226. We split the matrices into the marked and unmarked principal parts as a diagnostic and then replaced the incidence cost with a factor of $1/2$ on cross entries. An intermediate proposal failed a fresh minimum-eigenvalue test. The retained second proposal came from iteration 194. Fresh eigenvalue estimates guided the choice of conservative rational subtractions. Only the integer checks establish positivity.

Two other searches did not give positive candidates within 175 steps, one with a factor of $3/4$ and one with the six sites plus one of three specified additional dimers, charged with masks 381, 382 and 508. These tests do not rule out better optimizations. The independent [affine obstruction](limit.md) concerns just the two fixed templates. No private review data, reference solution or benchmark package files are included.

## Optional search commands

For the proof use the [shorter verification commands](README.md#reproduction). The following commands recreate the numerical procedure. Eigenvector ties and library choices can change the search path. Use only caches you have generated yourself. The two retained guides suffice without caches, C++ or a new optimization run.

```sh
s=$(mktemp -d)
export PYTHONPATH=../problem-98-correlations
export VECLIB_MAXIMUM_THREADS=1 OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
c++ -O3 -std=c++17 -ffast-math -fPIC -shared "$PYTHONPATH/contract.cc" -o "$s/contract.so"
python -B "$PYTHONPATH/pencil.py" "$s/cache"
python -B faces.py "$s" "$s/edge.gz" --snap search-seed.json.gz --masks 380 --charge 1.25 --nu 60 --limit 190 --steps 42 --iters 235
python -B probe.py "$s" edge/guide.json.gz
python -B coherence.py "$s" "$s/coh.gz" --snap edge/guide.json.gz --mask 380 --rho .5 --nu 35 --steps 46 --limit 170 --iters 200
python -B coherence.py "$s" "$s/coh-audit.json" --snap coherence/guide.json.gz --mask 380 --rho .5 --audit
```

The last diagnostic prints the fitted scalar first, then eigenvalues of matrices with that scalar subtracted. The archived integer verifier reads none of those eigenvalues.

## Final verification

The incidence replay took 830.004 seconds with peak RSS 2,636,152,832 bytes. The coherence replay took 686.834 seconds with peak RSS 3,278,815,232 bytes. These are process measurements from the two concurrent runs. Each checked 16 positive residuals, including both parity blocks of order 37,037. Both programs used disk panels of width 512. The [second reconstruction](replay.py) in a separate checkout without the search caches matched all sector and matrix fingerprints. It regenerated the operators and hashes using the same code, without a second factorization. The [negative controls](controls.py) rejected six deliberate changes, including a zero margin and a hash-only report. The local attenuation was compared against the sign mixture over all nine-bit occupation strings for each possible uniform choice of a triplet encoding.

# Problem 101 · The minimum time of a global two-atom Rydberg CZ gate

**Denis Titov (DTitovAI), independent researcher.** AI-assisted contribution to Physics Commons. The autonomous search and verification workflow are described in the [log](log.md).

In the perfect-blockade model with a single bounded drive, arbitrary measurable phase and free final single-qubit phases, the minimum dimensionless duration satisfies

$$\boxed{7.61131 < S_{\min} \le 7.611389402236 < 7.61139},\qquad S=T\Omega_{\max}.$$

The interval has width below 0.00008, less than 11 parts per million of its lower endpoint. The exact minimizer and its pulse shape remain undetermined. The result concerns this ideal model only.

- **Lower bound.** The public D24 result already proved $S>7.6$. A new rational certificate excludes every exact gate through $761131/100000$. The unmodified Problem 101 verifier returned [level A, milestone L4, score 100](check_output.txt) locally. [Proof](proof-lower.md) · [Independent exact replay](audit_lower.py) · [Replay output](audit_output.txt).
- **Upper bound.** A 4,096-piece pulse family contains an exact solution in a small parameter box. An interval computation proves the contraction and the phase branch. This is a separate mathematical claim for review, outside the scope of the upstream score. [Proof](proof-upper.md) · [Interval verifier](upper.py) · [Output](upper_output.txt).

## Verify the archived claims

Use Python 3.10 or newer in this directory. Only the first and fourth commands need the upstream verifier. Obtain `task/check.py` yourself from the [OpenPhysics-Bench release](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-rydberg-cz-time/tree/263cedcc4359147a545d43a230c32969e28e6df0/task) under its access terms. The Git blob ID used here is `2b09a10dbace51803f314a33806d1665b7277e45`. No benchmark files are included.

```sh
python3 -I /absolute/path/to/check.py submission
python3 -I audit_lower.py submission/certificate.json
python3 -I upper.py
python3 -I controls.py /absolute/path/to/check.py
```

The first three commands suffice for proof checking. The optional last command tests two deliberately corrupted certificates and a phase sequence of zeros. [Control results](controls_output.txt). These replays require only the Python standard library. The independent lower replay is designed specifically for this witness format.

## Optional numerical reconstruction

The search used Python 3.12, NumPy 2.3.5, SciPy 1.18.1 and C++17 on an Apple silicon CPU. From this directory, after installing NumPy and SciPy, run

```sh
cd search
c++ -std=c++17 -O3 -dynamiclib kernel.cpp -o kernel.dylib
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
python3 -B rebuild.py /tmp/cz-from-iterate
python3 -I /absolute/path/to/check.py /tmp/cz-from-iterate
python3 -I ../audit_lower.py /tmp/cz-from-iterate/certificate.json
python3 -B pulse_search.py /tmp/cz-angles.txt
```

On Linux replace `-dynamiclib` with `-fPIC -shared -pthread` and retain the output name. Use fresh output paths. The [search program](search/rebuild.py) recovers rational squares from the contributor's own numerical [checkpoint](search/iterate.npz). To rerun the semidefinite search from zero, add `--solve` and choose another output path. The [transcript](search/numerical_run.txt) identifies the iterate. The search and matrix factorization are sensitive to numerical libraries, conditioning and threading. A rerun may produce different coefficients or fail to find a positive budget. Recheck any regenerated certificate. The proofs of the archived bounds are independent of numerical convergence.

## Sources and provenance

- [Jandura and Pupillo (2022)](https://arxiv.org/abs/2202.00903) and [Fromonteil et al. (2024), Sec. on controlled-phase gates](https://arxiv.org/pdf/2402.12956#page=7) supply the numerical background. The latter quotes a duration rounded to 7.611.
- [Locher et al., v2, Eq. (6) and Table I](https://arxiv.org/pdf/2512.00843v2#page=23) give a smooth pulse of duration 7.61140652 with finite numerical infidelity. Their published functional form and rounded parameters seeded the upper-bound search.
- [Zhao et al., v2](https://arxiv.org/abs/2611.07388v2) motivate the charge decomposition and polynomial positivity method for a related exposure objective.
- [Physics Commons Problem 101](https://openrsi.foundation/openrsi-physics/#task-frontier-rydberg-cz-time), [OpenPhysics-Bench release card](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-rydberg-cz-time), [D24](https://openrsi.foundation/openrsi-physics/#D24) and [Ricardo Pinho's issue 48](https://github.com/OpenRSI-Foundation/physics-commons/issues/48) document the task and previous bounds. The existing L4 result and its public method summary were known during selection. These project pages are used for task specifications, credit and comparison.
- The scientific source cutoff is 25 November 2026. The research papers used above predate it. The new computation uses our own general-purpose numerical routines, including solver infrastructure developed in our Problem 73 work. No previous solution files, response trajectories, record data, author implementations or companion certificate archives were used as inputs. The proofs stand on the two explicit witnesses here.

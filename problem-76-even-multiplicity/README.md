# A uniform even family and a quadratic lower bound on its extensions

Denis Titov · Independent researcher

[OpenPhysics-Bench Problem 76](https://openrsi.foundation/openrsi-physics/#task-frontier-hec-even-family) · [Task package and checker](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-hec-even-family/tree/main/task)

The [single generator](proof.md) has a proof by an 80-state contraction for **every even size from six**. The five submitted cases have full maps and 62, 254, 1022, 4094 and 16382 independent saturating graphs.

**Main extension.** The [three simultaneous paths](triple.md) give at least $T(T+1)/2+\lfloor T/2\rfloor+1$ inequivalent genuine facets at $N=8+2T$, for every integer $T\ge0$. The [general rank argument](criterion.md) also gives integral generation of the saturation lattice. These are written claims for mathematical review. The [local official verdict](check_output.txt) covers the finite submission only. We request review especially of the multiplicity bound. Bo Chen's [earlier all-even result](https://github.com/OpenRSI-Foundation/physics-commons/issues/898) and [formalization](https://github.com/OpenRSI-Foundation/physics-commons/issues/1030) already address existence. The single generator may be equivalent. No priority claim is made for it. See also the [status discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/47).

## Reproduction

From this directory, with Python 3.12 and assertions enabled, run

~~~sh
python3 -B generate.py rebuilt
python3 -B uniform.py
python3 -B triple.py
python3 -B audit.py
~~~

These commands need only the standard library. The first reconstructs every data file in `submission/` (the prose report is separate). The last checks the delivered files, computes binary rank directly on min-cut coordinates and includes a damaged-table test. The finite table checks are part of the proof. Independent expansion tests are additional safeguards.

To reproduce the discovery search, use NumPy 2.3.5 and python-sat 1.8.dev24 with CaDiCaL 1.9.5 and run `python3 -B search/replay.py`. Solver versions can change the chosen tables. All tables are included and verified independently of the solver.

To use the upstream checker, obtain the cited package under its terms. From a directory containing its checker and required data, run `RSI_CHECK_WORKERS=4 python3 -IB check.py /path/to/submission` with the actual absolute path. The checker and reference files are excluded from this distribution.

[Verification output](checks.txt) · [Work log](log.md) · [Technical record](trace.jsonl) · [Submission report](submission/report.md) · [Digests](SHA256SUMS)

## Sources and scope

* [Bao, Nezami, Ooguri, Stoica, Sully and Walter](https://arxiv.org/abs/1505.07839) for cyclic inequalities and the contraction approach.
* [Czech and Wang](https://arxiv.org/abs/2209.10547), [Czech, Shuai, Wang and Zhang](https://arxiv.org/abs/2309.15145) and [Czech, Liu and Yu](https://arxiv.org/abs/2401.13029) for the seven-region and infinite-family background.
* [Hubeny and Liu](https://arxiv.org/abs/2609.22504v2) for tripartite form. [Grimaldi, Headrick, Hubeny and Shteyner](https://arxiv.org/abs/2601.09987v2) for comparison with region dominance.

Both parity constructions arose in the same study. Each directory supplies a standalone proof. The unit coefficient-sum argument and the rule for extending paths are shared. The two quadratic bounds apply to disjoint sizes. All conclusions concern the static graph entropy cone. We make no claim of an exhaustive classification or time-dependent result.

# Frontier 104 · A one-sided locality criterion for qubit Werner correlations

Denis Titov (DTitovAI), 7 December 2026. AI-assisted research note for independent review.

[Proof, 9 pages](werner.pdf) · [Typesetting source](werner.typ) · [Work log](log.md) · [Technical replay](trace/replay.jsonl)

## What is proved

For one copy of the noisy two-qubit singlet, consider arbitrary finite lists of qubit measurements on both sides. If every setting of one party is a rotated equal-weight trine or regular tetrahedral measurement, all the correlations admit a common local model through visibility **0.49√2** (about **0.692965**). With only regular tetrahedral measurements on that side, the guarantee extends through **0.49√3** (about **0.848705**). The other party is unrestricted. The rotations can vary independently.

The general sufficient condition in Section 1 uses the second moment of the Bloch vectors. Sections 5–7 extend the model to asymmetric settings. For three rank-one outcomes, Section 6 decides feasibility of the specified quadratic response functions at the target by rational operations on the three trace weights. Four-outcome examples are included. Section 8 bounds an auxiliary moment constant between 0.49 and about 0.490523024. These last numbers are not visibilities.

**Scope.** This is a restricted negative result for [Physics Commons Problem 104](https://openrsi.foundation/openrsi-physics/#task-frontier-werner-povm-bell). It neither exhibits a violation at 13749/20000 nor proves locality for all POVMs. The [official checker output](check_output.txt) is L0, 0/100 for one illustration inside the excluded class. The example is deliberately separated from the general mathematical proof. No change to the unrestricted threshold, L4 credit or priority is claimed.

## How to check the proof

Start with Sections 1–4 in the PDF. From this directory run the following with ordinary Python 3.9 or later. No network, numerical libraries or optimization solver are needed.

```sh
python3 -I -B verify_cover.py sharp.json.gz 490
python3 -I -B criterion.py
python3 -I -B trine.py
python3 -I -B tilted.py
python3 -I -B audit_rejection.py
```

The first command is the proof-critical computation. It verifies the entire five-dimensional cover with outward-rounded integer intervals. Expect 1,278 excluded boxes, 2,122 covered boxes and 1,640 verified response tables. The smallest certified unnormalized corner slack exceeds 0.000000188. See [verification.log](verification.log) for the integer numerator and denominator. The argument from the boxes to arbitrary finite setting lists uses convex separation, as detailed in the note.

The file `sharp.json.gz` is a gzipped JSON object. The root angles in degrees have ranges [54,79], [0,90], [0,90], [−90,90], [0,180] in the order a,b,f,d,g. An internal node [dimension,left,right] bisects at the midpoint. Negative leaves are tested for geometric impossibility. The other integers are zero-based table indices. Each table [n,labels,exceptions] assigns a raw label to each of 2n² cells. An override [cell,h0,h1,h2,h3] gives integer weights with denominator 10¹³. The exact quadratic repair in Section 4 is essential. The verifier trusts neither a stored classification nor any floating-point LP residual.

[criterion.py](criterion.py) verifies twelve irregular four-outcome settings in [asymmetric.json](asymmetric.json), including the exact failure of the simpler eigenvalue condition. For new inputs pass a JSON filename as an argument. [trine.py](trine.py) uses half traces, for instance `python3 -I trine.py 8/25 33/100 7/20`. A failed filter does not imply a Bell violation. The grid comparisons and negative controls supplement the proof.

## Rebuilding the examples and tables

```sh
python3 -I -B build_example.py
python3 -I /absolute/path/to/check.py "$PWD/submission"
```

Obtain the official checker separately from [OpenPhysics-Bench](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-werner-povm-bell) under its access conditions. The test uses four binary axes against twelve trines. Its classical bound is 36, while the quantum value is (24+8√3)v. At the target this gives 26.024386621305… . No checker, original task files or other benchmark assets are redistributed.

Optional discovery and independent numerical diagnostics used Python 3.12.14, NumPy 2.3.5 and SciPy 1.18.1. The generator below writes a new file. If rerunning the irregular-example search, use a disposable copy because it writes asymmetric.json.

```sh
python3 -I -B audit_numeric.py
(cd search && python3 -B generate.py regenerated)
python3 -I -B verify_cover.py search/regenerated.json.gz 490
```

The independent numerical audit uses tensor-product Gaussian quadrature and checks 30,000 random centered direction families plus the two regular cases. It is a diagnostic. The rigorous coverage argument uses the exact replay. A fresh generation reproduced the same decompressed JSON on the original environment. Gzip headers and LP choices may vary across platforms.

## Attribution and use

This problem comes from [OpenPhysics-Bench](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-werner-povm-bell). Sources, limitations, software and research context are in [log.md](log.md). OpenAI Codex assisted with mathematical development, experiments, checks and writing. No independent human verification is claimed. Original text and data are provided under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Original Python code is provided under the [Apache License 2.0](https://www.apache.org/licenses/LICENSE-2.0).

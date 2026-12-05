# Scalar primary dimensions near central charge one

Denis Titov (DTitovAI), independent researcher, with OpenAI Codex (GPT-6).

This supplement sharpens the accepted first-primary bound of 0.04 in frontier Problem 75 and gives finite constraints on the rest of the low-lying spectrum. Consider a compact unitary bosonic two-dimensional conformal field theory with a unique vacuum, equal left and right central charges, integer spins and a modular-invariant torus partition function. Both chiral orientations and arbitrary currents are included. The claim constrains any theory satisfying these hypotheses. Its existence at the specified charge is open. [Previous contribution](https://github.com/OpenRSI-Foundation/physics-commons/issues/229#issuecomment-7428906778) · [Proof](proof.md)

- At $c=1.003$ the first five nonvacuum scalar Virasoro primaries, in increasing dimension with multiplicity, obey the respective **strict** upper bounds 1/30, 0.50035, 0.53, 0.57, 0.68. At least eight scalar primaries lie below 1.5, nine below 2, ten below 3 and eleven below 4. Every operator counted below 2 is relevant in two dimensions.
- If the second scalar has dimension at least 0.2, the lightest scalar must have dimension strictly between 0.0004 and 0.000601.
- For all $1.0025\le c\le 1.0043$, the lightest scalar has dimension below 0.04. Uniform lower bounds on scalar multiplicity give 3 below 0.54, 4 below 0.58, 5 below 0.8, 7 below 1.5, 8 below 2, 9 below 3. The covering intervals and their endpoints are checked explicitly.
- At $c=1.003$, $(0,1/30)$ (at least 1), $[0.04,0.53)$ (at least 2), $[0.54,2.01)$ (at least 1) contain scalar primaries, giving at least **3 distinct scaling dimensions**.
- For every charge in the interval, $(0,0.04)$ (at least 1), $[0.04,0.53)$ (at least 2), $[0.5397,2.1)$ (at least 2) contain scalar primaries, giving at least **3 distinct scaling dimensions**.

The project CLI gives **A/L4, 100/100** for its built-in target $\Delta_1<0.10$. The original replay routine also returns 100 when the stronger first-primary threshold 1/30 is supplied explicitly. A separate open interval-arithmetic verifier proves the scalar counts, disjoint intervals and central-charge ranges. The earlier acceptance in issue 229 records the preceding certificate. [Project output](check_output.txt) · [Computed bounds and hashes](verification.json)

At $c=1.003$, a subsequent order-77 certificate sharpens the first bound to **0.0332**. The independent 896-bit calculation forces incompatible integer bounds of 4 and 3. The original project replay gives 100/100 at the exact rational gap $83/2500$. [Coefficients](coefficients/point-refinement.json) · [Verdicts and fingerprints](point-refinement-verdict.json)

## Reproduction

Python 3 and python-flint 0.9.0 suffice for every open mathematical verification. Execute from this directory.

```sh
python verify_all.py
python rebuild.py coefficients/point.json rebuilt.json
cmp rebuilt.json submission/certificate.json
```

The first command uses 896-bit Arb enclosures to verify the inequalities on every allowed spin and dimension, the unbounded tails, the continuous charge intervals and the prerequisites used by each count. The rational coefficient input for every claim is listed in the manifest. [Manifest](claims.json) · [Independent implementation](verify_all.py)

For the project’s two runs, supply your separately obtained original verifier from the pinned release. Its SHA-256 is `6c58131874b65506a9eef9730133c4bdc9be32ddf92812949a641de403addc83`.

```sh
python -I /path/to/task/check.py submission
python -I replay.py /path/to/task/check.py submission 1003/1000 1/30
```

The coefficient search reused our earlier public vectors, followed by constrained linear programs, quadratic projections and continuous sign verification. [Original certificate and generator](https://github.com/DTitovAI/physics-commons-research/tree/89e1326874bfe57023deecadf1f06a3b177ebbaf/problem-75-virasoro) · [Research log](log.md) · [Redacted execution record](trajectory.jsonl) · [Project’s verifier release](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-virasoro-gap-c1003/tree/3376374d3aabebedc46dd37d0cbde196a072fcd5)

Original code is available under Apache-2.0. Original text and certificate data are available under CC BY 4.0.

To reproduce the final point refinement, first create a temporary output directory, then run the following commands from here.

~~~sh
mkdir -p /tmp/virasoro-0332
python audit.py coefficients/point-refinement.json 1.003 1.003 .0332
python rebuild.py coefficients/point-refinement.json /tmp/virasoro-0332/certificate.json
python -I replay.py /path/to/task/check.py /tmp/virasoro-0332 1.003 .0332
~~~

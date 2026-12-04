# A Virasoro primary below 0.04 at c = 1.003

A compact unitary bosonic two-dimensional CFT with equal left and right central charges $c=1003/1000$, integer spins, a unique vacuum and modular invariance has a nonvacuum scalar Virasoro primary with $\Delta<1/25=0.04$. The two signs of spin may have different multiplicities, and chiral primaries are allowed. A second certificate gives $\Delta<2/25=0.08$ at **every** $c\in[1.0029,1.0031]$ under the same assumptions. Both statements are conditional on the CFT axioms.

The public discovery D18 previously established the unrestricted bound 0.10. Benjamin, Langhoff, Li and Thaler gave 0.041 assuming parity and excluding extra currents. Their use of spin-one windows builds on the integrality method of Fitzpatrick and Li. Nakayama obtained a different crossing bound at other central charges. The claimed contribution is the new rational certificate and its stricter exclusion, plus the continuous charge interval. [Discovery D18](https://openrsi.foundation/openrsi-physics/#D18) · [Fitzpatrick and Li](https://arxiv.org/abs/2308.08725) · [Benjamin et al.](https://arxiv.org/abs/2611.07011) · [Nakayama](https://arxiv.org/abs/2611.03217)

## Proof and checks

Both main functionals have derivative order 65. The common positive-spin bulk window is $1\le\Delta<15$. Count its bulk primaries, add spin-one positive chiral primaries and subtract positive spin-two chiral primaries. If there were no primary below the proposed gap, this integer would have to be at least 4 and at most 3. The sign proofs cover all bulk dimensions, all signed spins and both chiral sectors. [Proof](proof.md) · [Exact verdicts and coefficient hashes](verification.json)

The fixed project CLI awards **A/L4, 100** for its target $\Delta<0.10$. The original replay routine also certifies the tighter rational threshold when called with an explicit gap. A separate proof using python-flint/Arb checks the tighter point and the entire second interval without the project software. [Default CLI output](check_output.txt) · [OpenPhysics-Bench dataset, pinned release](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-virasoro-gap-c1003/tree/3376374d3aabebedc46dd37d0cbde196a072fcd5)

## Reproduction

The open verification requires Python 3 and python-flint 0.9.0. It is deterministic and uses ball arithmetic at 896 bits. Run from this directory with the following commands.

```sh
python audit.py laguerre.json 1003/1000 1003/1000 1/25
python audit.py laguerre_band.json 1.0029 1.0031 2/25
python rebuild.py laguerre.json rebuilt.json
cmp rebuilt.json submission/certificate.json
```

For the project checks, obtain `task/check.py` from the pinned release with your own research access and supply its path below. Its SHA-256 is `6c58131874b65506a9eef9730133c4bdc9be32ddf92812949a641de403addc83`.

```sh
python -I /path/to/task/check.py submission
python -I replay.py /path/to/task/check.py submission 1003/1000 1/25
```

The two Laguerre files store signed integer numerators with denominator $10^{11}$, grouped by increasing odd total order, then by increasing left derivative order. `rebuild.py` converts the primary pair into the project's exact integer format using only the Python standard library. The checked file has SHA-256 `b402030a2383108fb5cee6d5e8644a367af5fed3acbff365b09bf2e9b3a00e6e`.

## Regenerating the final optimizer step

The seed is an intermediate pair from this run. It was saved before the last constrained quadratic projections. The two commands below generated the final numerator vectors in the main certificate. The search used Python 3.12.14, NumPy 2.3.5, SciPy 1.18.1, HiGHS 1.16.1 and Clarabel. With these vectors, the rigorous replay only needs the public coefficient file and Arb.

```sh
python search.py lower.json --seed discovery_seed.json --quadratic --order 65 --tail 27 --top 23 --window 15 --gap 1/25 --sign 1 --vacuum 3.0006 --margin .00004
python search.py upper.json --seed discovery_seed.json --quadratic --order 65 --tail 27 --top 23 --window 15 --gap 1/25 --sign -1 --vacuum -3.996 --margin .00007
```

## Discovery and provenance

The optimization used SciPy's generalized Laguerre evaluation, HiGHS and Clarabel. The public search program implements linear and quadratic searches with adaptive insertion of violated half-space constraints. It can start from zero or use an independently generated earlier vector via `--seed`. Search output can vary with solver and settings. The coefficient files are the inputs for exact reproduction of the proof. [Search program](search.py) · [Research log](log.md) · [Redacted execution trajectory](trajectory.jsonl)

Denis Titov (DTitovAI), independent researcher, with OpenAI Codex (GPT-6). Original code is released under Apache-2.0. Original text and certificate data are released under CC BY 4.0. This work uses **OpenPhysics-Bench**, frontier Problem 75, as the evaluation task. [Public dataset card and project citation](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-virasoro-gap-c1003) · [Physics Commons submission instructions](https://openrsi.foundation/openrsi-physics/join.txt)

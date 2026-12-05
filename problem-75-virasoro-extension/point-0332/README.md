# Scalar Virasoro gap below 0.0332 at c = 1.003

For any compact unitary bosonic two-dimensional conformal field theory at equal left and right central charges 1.003, with a unique vacuum, integer spins and modular-invariant torus partition function, the lightest nonvacuum scalar Virasoro primary has dimension strictly below 83/2500. The argument allows currents and both chiral orientations. The existence of such a theory at precisely this charge is open.

[Native project input](submission/certificate.json) · [Default project verdict at 0.10](check_output.txt) · [Project replay at 83/2500](explicit-gap.json) · [Independent interval proof at 83/2500](independent-arb.json)

The default verifier reads the enclosed certificate and awards 100/100, A/L4, for its fixed threshold of 0.10. Its replay function at the exact gap 83/2500 also returns 100. An independent 896-bit Arb calculation derives incompatible lower and upper bounds of four and three on the same integer under the contrary gap hypothesis. The [full proof and multiplicity bounds](../README.md), [rational coefficients](../coefficients/point-refinement.json), [research log](log.md) and [redacted execution record](../trajectory.jsonl) accompany the input. The certificate SHA-256 is `04dd040f7c10df700eaa73e11853d8981484c408d44f075e5eb903e9cf59c309`.

## Reproduction

From the enclosing `problem-75-virasoro-extension` directory, using Python with python-flint 0.9.0 and a separately obtained copy of the [original project verifier](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-virasoro-gap-c1003/tree/3376374d3aabebedc46dd37d0cbde196a072fcd5), run:

```sh
python rebuild.py coefficients/point-refinement.json rebuilt-0332.json
cmp rebuilt-0332.json point-0332/submission/certificate.json
python -I /path/to/check.py point-0332/submission
python -I replay.py /path/to/check.py point-0332/submission 1003/1000 83/2500
python audit.py coefficients/point-refinement.json 1003/1000 1003/1000 83/2500
python verify_all.py
```

The last command verifies the companion scalar-count and interval statements. The [earlier issue](https://github.com/OpenRSI-Foundation/physics-commons/issues/229#issuecomment-7428906778) records the accepted 0.04 result. The [dated supplement](https://github.com/OpenRSI-Foundation/physics-commons/issues/229#issuecomment-7431919269) records the later improvements.

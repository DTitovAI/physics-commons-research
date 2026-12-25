# Work log for PC-2848

25 December 2026, UTC. Source and test records are in [the technical extract](trace.jsonl).

1. Compared the question with [Kozlov](https://doi.org/10.4213/rm10261e), especially the distinction between the analytic assertion and the question on continuous invariants. Searched issue titles and bodies with the padded and unpadded problem numbers and checked the public catalogue. No earlier solution was identified in those comparisons.
2. At fixed good frequency, energy does not specify a torus. To compare different tori, the useful quantity was the difference of two Fourier primitives at nearby angles. Bounding each primitive separately loses the small shift. Removing slabs with widths proportional to the radius of the frequency ball restores a summable estimate on the difference.
3. Added the cyclic-coordinate primitive to check whether cyclic invariance was needed. Checked the resonance limit again using the derivative of the primitive. Treated coincident resonances and the zero-frequency fiber separately.
4. Ran the local test with Python from this directory using the command below. It checks the straightening identities and samples a signed angular displacement at four detunings, including both signs of the coupling. The largest final shift discrepancy is below 0.000002 in this test. See [output](checks.txt).

    python3 -I -B check.py

The numerical test is diagnostic. The solution rests on the analytic proof. There is no official checker for this problem.

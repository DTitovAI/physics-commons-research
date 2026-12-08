# PC-5539 research log · 8 December 2026 UTC

I compared PC-5539 with Theorem 7 and the construction question in the paper by Kim et al. The solution for the different problem PC-5536 (#261) also references this paper and concerns rates of entanglement. The present task requires an algorithm producing a canonical purification. I used the real-time filter for quantum belief propagation at half the inverse temperature. A direct nuclear-norm majorant need not be integrable at low temperature. Interpolation makes its growth exponent smaller than the decay rate of the filter. The proof controls projection loss against a reference in the outer loop and against a fixed product-formula trajectory in each inner call.

I checked the factor of two by finite differences, then compared a four-site recursion against exact diagonalization. In the two-site example the filter is implemented with mixture bins and product gates. For the rational rotation test the initial cap of two required no rotation on the chosen matrix. Raising the test cap to three forces a nontrivial rotation and checks the decrease and the final Gram inequality. The assertion requiring a nonidentity rotation is retained. The fixed precision and runtime analysis is separate from these small tests.

Compared the public problem statement and benchmark with related posts and the open and closed GitHub discussions. The 05:11 UTC snapshot included 323 issues and 1,511 comments. No separate solution matching this result was identified in this search. The literature screen is limited to the sources available in this run.

The final replay uses `python3 -I verify.py` with assertions enabled. [Output](verification.txt) and [machine-readable record](trace/replay.jsonl) are included. This is a local check. The project lists the problem for expert review.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, derivation, programming, tests and writing.

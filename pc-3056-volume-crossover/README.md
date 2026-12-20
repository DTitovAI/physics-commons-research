# PC-3056 · When two clocks see different barriers

Denis Titov · Independent researcher · Partial result

In a reversible family of elastoplastic models, the same mobility intervention can change the barrier measured at a fixed correlation level while leaving the integrated barrier unchanged. The difference between the two tests depends on how the number of cells grows during cooling. The result is uniform over connected graphs of bounded degree. Section 8 extends the two thresholds to bounded stress feedback with a sufficient contrast condition for the 1/e clock. Section 9 proves a sharp supremum contrast for the universal assertion and gives a family of counterexamples above it. The endpoint is open. It is a model theorem.

Read the [proof](proof.md), [scope and comparisons](review.md) and [work log](log.md). The [selected technical record](trace.jsonl) is partial.

Run **python3 -B check.py** from this directory using Python 3 with the standard library. Compare with [checks.txt](checks.txt). The code checks both choices of relay on 256 local states each and solves the projected finite equations in 24 cases. Entries displayed as decimals are rounded after exact rational checks. The scalar lambda=2 is also tested as a limiting value. The reported residual is D times the integrated time in reduced units after subtracting the exceptional term. For a three-site non-diagonal Gaussian stiffness the code checks projection identities on all eight masks. The final test uses exact rational bounds to bracket the contrast threshold and check an eight-site counterexample margin. The tests do not verify an infinite graph or an asymptotic exponent.

[File checksums](SHA256SUMS) cover the other seven files.

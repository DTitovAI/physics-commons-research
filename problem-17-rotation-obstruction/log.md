# Selected technical record, 22 December 2026 UTC

* 16:21–16:23 UTC. Read the benchmark and checked the reference density. A date-filtered web search also returned post-freeze headings and snippets on global synchrony and threshold claims. They were excluded. No post-freeze paper or supplementary material was opened for the proof. Project titles were visible in an administrative inventory.
* 16:26–16:28 UTC. Explored a seven-group parameterization. A symmetric split failed the stability test. Changing half sizes gave positive margins in a floating coarse model, without a verified finite improvement.
* 16:28–16:29 UTC. Switched to excluding phase distributions via the two trigonometric Hessian tests. Optimized a price for missing edges and checked Fourier majorants. This did not exclude order seven at the reference density.
* 16:30–16:32 UTC. Introduced a degree multiplier indexed by an independent third angle. Solved sampled linear programs for its values, then checked every grid node and a uniform interpolation bound with rational arithmetic. Built a 512-vertex calibration from scratch and ran the public checker with its built-in records.
* 16:33–16:36 UTC. Completed the proof, tested the unfolded three-angle formula and checked the effects of a constant-price substitution.

Only selected technical files are included in the trace. Times on them are UTC modification times. Private data are excluded. The trace omits some searches and intermediate changes.

## Reproducible operations

The exploratory runs invoked Python with NumPy and SciPy on macro.py, testsplit.py, rot.py, lp.py, mom.py, triple.py, multi.py and fit.py. The last fit produced the rational tables after rounding. The scripts and selected outputs are in the snapshot file. The search restrictions on neighbor counts were discarded in the exact checks. Commands from the result folder, using CHECKER for the official tests folder, were as follows.

    python3 -I -B verify.py
    python3 -I -B build.py
    RSI_CHECK_WORKERS=4 python3 -I -B CHECKER/check.py submission
    python3 -I -B stress.py

Each triple table passed 1681 nodes and the interpolation bound. The graph passed with n=512, minimum degree 348, score 2.4921. The table proof is a separate result.

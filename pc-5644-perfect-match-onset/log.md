# PC-5644 · Development notes · 21 December 2026 UTC

1. Compared the ordinary linear test with [#413](https://github.com/OpenRSI-Foundation/physics-commons/issues/413), [#612](https://github.com/OpenRSI-Foundation/physics-commons/issues/612) and [the proposed Fourier attack](https://arxiv.org/abs/2606.20396v2). The goal was a converse with the original devices.
2. Compressed the deterministic setting to its orthogonal complement. A diagonal correction made the dual tight on a flat transverse input, with a controlled loss off that plane.
3. Checked a loophole when the total allowed loss reaches 1. The extra complement effect can then be essential. A concavity reduction to two endpoints and the norm of a two-by-two cross Gram matrix exclude this regime at the proposed onset.
4. Used all output rows in a dilation to check the persistence of optimality just below the onset. An independent rotation into the peak block gives the weaker explicit estimate valid at every lower cap.
5. Checked the rational coefficients and the complex Fourier constructions. The separate NumPy diagnostic covers 152 dual matrices. Neither the diagnostic nor this proof covers the full global optimality conjecture.

The [technical record](trace.jsonl) is a selected extract of source checks, dated technical summaries, snapshots and computation outputs. Some summaries were entered after the corresponding step. Its timestamps record when entries were made or files saved. It omits previous sessions and unselected searches, intermediate calculations, edits and other events. It is not an exhaustive session transcript.

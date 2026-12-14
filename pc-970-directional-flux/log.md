# How to review this result

The [technical selection](actions.jsonl) contains 27 UTC entries from development with OpenAI Codex (GPT-6). It records the problem and source checks, the distinction between kinetic and total flux, the covariance and mean-profile estimates, sharpening the nonlinear sum, manuscript changes, rational checks and auxiliary Lean results. It is a normalized technical selection with local and personal identifiers omitted where applicable. It is not a full session export. The abstract of the Physics of Fluids paper was checked through Crossref. The results do not require data from that paper.

Use **python3 -IB replay.py**. The [replay](replay.py) rebuilds seven files in memory from eleven writes and edits, compares all hashes and final bytes, and matches the Lean source hash. The log, selection and replay utility are excluded from their own replay. For mathematical and software checks see the [instructions](README.md).

For review, the exact stationary balance is the starting point. The main estimates to examine are (5) through (11), especially the force polarization, the treatment of modes on the vertical axis and the conditions for the two-parameter limit. An octave fit alone gives no control of the remaining dissipative tail. The example with prescribed marginals uses a weaker class than dynamically stationary ensembles.

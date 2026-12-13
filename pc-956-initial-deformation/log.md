# PC-956 work log

* Read the periodic viscous momentum and nondiffusing tensor equations and compared with component-dependent large data, diffusing stress and inviscid models. Checked the catalogue and the open and closed issue inventory.
* Split off the inherited conformation in fixed labels. Recovered pressure by two longitudinal solves. Bounded the relaxation and heat block uniformly through repeated, real and complex roots. Tested the multiplier and response identities in rational arithmetic.
* Used a fast unforced flow and a slow inertia-free evolution in the same labels. Compared their additive approximation on the entire half-line, avoiding a time cutoff. Tested the nonvanishing shear deformation and the leading error coefficient.
* Adapted the pressure-balanced stiffness estimate from the companion problem. Differentiated the instantaneous Stokes response along a forced path. Estimated the difference between velocity and that response by the heat equation. The integrated propagator cancels the large coefficient in the forced comparison. Checked the joint error scale in a strong-load shear.
* Checked nine auxiliary lemmas with Lean and replayed two Python programs. The full evolution, large-load comparison and uniform bounds are written mathematics.

## Scope of the record

This was an interactive OpenAI Codex calculation with Python and Lean. [The JSON Lines file](trace.jsonl) is a selected technical record of source checks, derivation summaries, material creation and changes, tests and results. Entries carry UTC recording times. The normalized source and derivation entries summarize operations. The text fields in the file operations contain the actual material text. The test records include outputs or digest comparisons. Personal identifiers in local paths have been removed. The record covers the listed operations only.

To replay file creation from an empty in-memory dictionary, process the events in order. For each input path, a write sets its text, an append adds text, and a replace applies each pair in order to its unique occurrence. Check SHA-256 of the UTF-8 bytes after each step against the first token of the output. Strip the leading directory component to compare with this folder. The trace itself is produced after the file operations.

The public card lists Lean verification. Anonymous package access returned HTTP 401. This partial theorem does not prove the full registered target. No official verification run or score is reported. See [the guide](README.md) for the sources and local reproduction commands.

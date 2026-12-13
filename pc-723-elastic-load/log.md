# PC-723 work log

* Compared the public problem with the nondiffusive creeping-flow formulation, existing continuation, stability and transient-growth results. Checked the catalogue and the open and closed issue inventory.
* Changed to material coordinates and subtracted the balanced part of the stress and pressure. Differentiating the instantaneous Stokes solve exposed a decaying coefficient times a fixed stiffness operator. To transfer its Hilbert-space bound to the Fourier algebra, controlled the columns in each dilation residue class.
* Compared the flow at time one with two static predictors and computed the exact error orders using shear. Verified the flux and cofactor cancellations and a finite constrained-energy Hessian independently.
* Tested necessity by linearizing the time-one response, then used a localized radial load to produce a negative direction. Checked the polar reduction with rational polynomials. Isolated the leading growing subspace to control the nonlinear remainder at a fixed observation time.
* Checked seven elementary lemmas with Lean and replayed all three Python programs. The eigenvalue argument, global existence, nonlinear instability and estimates for all frequencies remain written mathematics.

## Scope of the record

This was an interactive OpenAI Codex calculation with Python and Lean. [The JSON Lines file](trace.jsonl) is a selected technical record of source checks, derivation summaries, material creation and changes, tests and results. Entries carry UTC recording times. The normalized source and derivation entries summarize operations. The text fields in the file operations contain the actual material text. The test records include outputs or digest comparisons. Personal identifiers in local paths have been removed. The record covers the listed operations only.

To replay file creation from an empty in-memory dictionary, process the events in order. For each input path, a write sets its text, an append adds text, and a replace applies each pair in order to its unique occurrence. Check SHA-256 of the UTF-8 bytes after each step against the first token of the output. Strip the leading directory component to compare with this folder. The trace itself is produced after the file operations.

The public card lists Lean verification. Anonymous package access returned HTTP 401. This partial theorem does not prove the full registered target. No official verification run or score is reported. See [the guide](README.md) for the sources and local reproduction commands.

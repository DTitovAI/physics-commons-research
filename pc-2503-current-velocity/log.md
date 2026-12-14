# Work log for PC-2503

13 December 2026 UTC · OpenAI Codex (GPT-6) assisted the literature comparison, derivation, drafting and checks.

1. Read the task and the references collected in Section 6 of the [proof](proof.md). Compared the velocity problem with the classical hydrodynamic argument, the existing optical inverse problems, current recursions and string estimates.
2. Used the midpoint thermal norm to obtain moments at all orders without an extra high-energy growth assumption. Factored the even and odd coefficients into weights and reciprocal link costs. A finite cut only gives a positive bound at positive resolution. The trial function in the cumulative resistance coordinate gives a uniform lower envelope when all cuts are controlled.
3. Checked the converse with an upper bound at a frequency selected separately for each cut. Tested the difference between a compensated pair of modified links and a single remote modification. A sole finite prefix cannot distinguish the two constant-tail extensions at all orders needed for transport.
4. Ran python3 -IB checks.py. The script reconstructed 80 sets of recurrence coefficients and verified 400 envelope and 2980 two-sided comparisons. The pair matching through degree 15 gave normalized limiting responses 1 and 1/100. Two style warnings from lake env lean Chain.lean were removed. All eight auxiliary lemmas passed.
5. Derived the uniform two-sided scale for a broadened intraband line, with the optional cutoff. Ran python3 -IB scales.py, checking the rational constant inequalities and 2400 exact weak-link prefix identities. Repeated the Python checks in a fresh directory and the Lean run. Results matched.
6. Rechecked the catalog, public issue titles and descriptions and the submission form. Found no earlier direct submission in this comparison.

The [technical record](trace.jsonl) is a normalized selection of technical actions with UTC timestamps. Research checks are summaries recorded at documentation time. File events carry contents or changes and digests, and test events cover the local checks. Local identifiers have been removed. This record reconstructs the ten other original files in [the initial version](https://github.com/DTitovAI/physics-commons-research/tree/9458117df4a7443f9c78774c79dd725cdb2cf206/pc-2503-current-velocity). The interpretation of the prescribed equilibrium data requires expert review.

## Revision of 14 December 2026 UTC

OpenAI Codex (GPT-6) assisted this revision. The [review request](https://github.com/OpenRSI-Foundation/physics-commons/issues/848#issuecomment-7695080862) led to the following changes.

1. Narrowed the general claim to a spectral envelope and distinguished the Gibbs time, the free interpolation time and the information in the full moment sequence. Checked how the earlier line-shape guarantee changes under the arbitrary-time substitution.
2. Examined the elastic-disorder example in the framework of the block Anderson chain. Calculated the two-energy current kernel, its diagonal and the band-centre density pole by resolvent methods. The shape of the diagonal gives the direction of the finite-temperature midpoint inequality.
3. Derived the rescaled difference law. Treated its fixed cuts by generating functions and moving cuts by the continuity theorem for canonical systems. Obtained a finite-input estimate using pointwise positivity of the midpoint autocorrelation in the charge example.
4. Changed the orbital content of the same model. Derived fixed-temperature estimates for thermal dilution and virtual motion through detuned levels. Evaluated the rescaled low-temperature heat law and its cut ratios.
5. Repeated the two original Python tests, checked six further algebra lemmas in Lean and compared the microscopic formulas with the numerical diagnostics. Expanded the dimensionless integration window to resolve high moments. None of these tests replaces review of the measure limits, transport interpretation or novelty.

[Revision technical record](revision.jsonl) is an edited selection of technical events in UTC. It includes source retrieval metadata, research and comparison summaries, file contents or edits with hashes, and verification results. Summary timestamps refer to recording the summaries. Authoring events include intermediate edits. Technical records use relative file names and omit local identifiers. The two selections and [replay script](replay.py) document reproducibility of the material files. They are not an exhaustive event history.

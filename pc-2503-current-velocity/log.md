# Work log for PC-2503

13 December 2026 UTC · OpenAI Codex (GPT-6) assisted the literature comparison, derivation, drafting and checks.

1. Read the task and the references collected in Section 6 of the [proof](proof.md). Compared the velocity problem with the classical hydrodynamic argument, the existing optical inverse problems, current recursions and string estimates.
2. Used the midpoint thermal norm to obtain moments at all orders without an extra high-energy growth assumption. Factored the even and odd coefficients into weights and reciprocal link costs. A finite cut only gives a positive bound at positive resolution. The trial function in the cumulative resistance coordinate gives a uniform lower envelope when all cuts are controlled.
3. Checked the converse with an upper bound at a frequency selected separately for each cut. Tested the difference between a compensated pair of modified links and a single remote modification. A sole finite prefix cannot distinguish the two constant-tail extensions at all orders needed for transport.
4. Ran python3 -IB checks.py. The script reconstructed 80 sets of recurrence coefficients and verified 400 envelope and 2980 two-sided comparisons. The pair matching through degree 15 gave normalized limiting responses 1 and 1/100. Two style warnings from lake env lean Chain.lean were removed. All eight auxiliary lemmas passed.
5. Derived the uniform two-sided scale for a broadened intraband line, with the optional cutoff. Ran python3 -IB scales.py, checking the rational constant inequalities and 2400 exact weak-link prefix identities. Repeated the Python checks in a fresh directory and the Lean run. Results matched.
6. Rechecked the catalog, public issue titles and descriptions and the submission form. Found no earlier direct submission in this comparison.

The [technical record](trace.jsonl) is a normalized selection of technical actions with UTC timestamps. Research checks are summaries recorded at documentation time. File events carry contents or changes and digests, and test events cover the local checks. Local identifiers have been removed. The selection reconstructs all other files in this folder. The full proof and interpretation of the prescribed equilibrium data require expert review.

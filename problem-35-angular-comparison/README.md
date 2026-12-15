# How much can nonspherical densities gain in the two-electron Lieb–Oxford problem?

Denis Titov (Independent researcher), assisted by OpenAI Codex. Proposed partial mathematical result for review.

[Full proof](proof.md) · [Sources and scope](sources.md) · [Arithmetic checks](check.py) · [Technical log](log.md)

The direct Coulomb energy and the density cost both decrease on rotational averaging. I compare their **decrements** with an explicit coefficient of 1.255. Randomly rotating a pair together preserves its interaction, so every admissible coupling is covered. A separate elementary radial trial gives a quotient above 1.255.

- Section 1 gives the quantitative comparison and its implication for the original quotient. Sections 2–4 give a neighborhood of each radial profile in mass distance, including a way to eliminate the translation mode.
- Section 5 proves the same comparison without an amplitude restriction for densities whose angular harmonics through degree three, apart from the mean, vanish on almost every sphere. Cubic symmetry suffices. The supremum for this class is exactly the radial supremum.
- Sections 6 and 8 treat two additional regimes at a geometric median without any symmetry assumption. Section 7 gives sharp limiting constants for angular concentration in terms of the one-particle constant. Section 9 gives a radial calibration example independent of the earlier shooting calculation.

The main open case is a finite departure from spherical symmetry with nontrivial low angular degrees. The unrestricted constant and other particle counts remain outside the result. No new finite-grid record is claimed.

Run from this directory with standard Python 3.12:

~~~sh
python3 -IB check.py
python3 -IB replay.py
~~~

The first program proves scalar estimates using rational arithmetic. Its decimal output is illustrative. It does not verify the functional analysis. The second compares file hashes after an in-memory replay of selected technical file operations. It does not execute historical commands.

The [record](actions.jsonl) includes exploratory work, negative tests, technical source notes, edits and numerical cross-checks. The optional exploratory computations used NumPy, SciPy and SymPy. The proof and the arithmetic verifier have no dependency on those packages.

## Separate finite control

The [polygonal input](submission/N2.json) samples quantiles of the Section 9 polynomial density at cubic mass knots. The local benchmark check with built-in records certifies at least 1.2552974807979689, enough for the strict separation. This lower trial is deliberately simple and below the earlier #1194 example. Its [checker output](check_output.txt) applies only to this separate polygonal law. The upper comparison has to be reviewed mathematically.

~~~sh
python3 -IB trial.py new-trial
cmp new-trial/N2.json submission/N2.json
RSI_CHECK_PROCS=2 python3 -IB CHECKER_PATH/check.py submission
~~~

Use the authorized Problem 35 checker for the last command. No protected benchmark program or task file is distributed here.

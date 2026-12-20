# Checking the SU(3) enclosure

The [proof](proof.md) gives a uniform interval of width 0.2382 for [YM-C11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-C11). The new bounds are 0.4468 and 0.685. The target width is 0.001. This is a partial mathematical submission.

Run the following in this directory under Python 3.9 or later with assertions enabled. There are no network, solver or package dependencies for verification.

    python3 -I -B incidence.py
    python3 -I -B color.py
    python3 -I -B radial.py
    python3 -I -B bounds.py
    python3 -I -B integral.py

* [Incidence](incidence.py) enumerates the local geometry of the 32 varied links, including frame disjointness, and repeats it modulo 5, 6 and 7.
* [Colour factors](color.py) constructs the four projectors in the two colour tensor products and checks the coefficients of a single incoming fundamental link.
* [Radial identities](radial.py) verifies (9) by the radial divergence formula in eigenangles, clearing the Weyl weight. This is an alternative to the calculation in the proof.
* [Scalar bounds](bounds.py) checks (2)–(4), the character truncation, finite norm and elimination inequalities, and failure of the same final bound at 0.447.
* [Quadrature](integral.py) checks the sign in (5) by integer intervals with analytic error allowance. The output states the units of the bounds. No floating-point sign test is used.

See [output](checks.txt), [research log](log.md), [selected technical record](trace.jsonl) and [file digests](SHA256SUMS). The earlier exploration scripts are optional. The files with names beginning with search include numerical diagnostics. The verification scripts stand on their own. The technical record also includes two superseded tests deliberately retained with their failures, distinct from verification of the current files.

Human review is particularly useful for the conditional changes of variables in §§2–3 and the operator comparison in §7. The checks do not establish those analytic steps independently. No official checker verdict or external expert assessment is claimed.

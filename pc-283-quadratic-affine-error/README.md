# PC-283 · How accurately can two affine response tables simulate a qubit pair?

Denis Titov · Independent researcher · [Physics Commons](https://openrsi.foundation/openrsi-physics/#commons/p/PC-283)

For $p$ just above $1/2$, the optimal worst-input total variation error is of order $(2p-1)^2$ if Bob uses two affine threshold rules on the Bloch sphere. Centered hemispheres already attain this order. Alice may use arbitrary randomized routing. For general tables there is a lower bound on the sum of the simulation error and their expected distance from affine tables.

* [Theorem, upper protocol and forced geometry](proof.md)
* [Localized lower bound and conclusion](strip.md)
* [Related work, limitations and internal review](review.md)
* [Work log](log.md) and [selected technical records](trace.jsonl)

## Diagnostics

Use Python 3, NumPy and SciPy. Run these separately in this directory with assertions enabled.

    python3 -B check.py
    python3 -B finite.py

[check.txt](check.txt) records the density, signed-query and offset tests. [finite.txt](finite.txt) records an exploratory unrestricted linear program. Small differences in quadrature and residuals are expected. The former was run with NumPy 1.26.4 and SciPy 1.13.1. The latter needs a SciPy build with HiGHS. File integrity can be checked with 'shasum -a 256 -c SHA256SUMS'.

The [written claim in the checker input directory](submission/statement.md) can be passed to the registered verifier by running `python3 -I -B <verifier>/check.py submission` from this directory with an authorized local copy of task PC-000283. The [registered verdict](check_output.txt) is negative because there is no witness.json. The program from [OpenPhysics-Bench, physics-commons-tasks](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks) checks a finite unrestricted separating certificate. No such certificate is claimed. The analytic approximation theorem requires mathematical review. The verifier and its inputs are not redistributed.

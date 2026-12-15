# Radial two-electron Lieb–Oxford constant

Proposed sharp continuous bound and unique optimal radial shape, up to scale, for Problem 35. The constant is in (1.2565571895916, 1.2565571895919). The proof allows hollow cores, radial gaps and arbitrary joint laws with the specified radial one-body density. The spherically symmetric optimum initially increases away from the center. This is a partial result for the full problem.

The [proof](proof.md) reduces to two paired inverse radii, corrects a tangent estimate by a polynomial times the squared deviation, and certifies a two-parameter boundary value problem. The upper bound and the attaining continuous distribution are proved together. The finite example has a separate, lower certified value.

## Reproduce the theorem

From this directory, use Python 3.12 and python-flint 0.9.0. The verifier uses Arb balls, power series, Taylor remainders and real interval Jacobians. It requires no benchmark files. SymPy 1.14.0 is used only for an optional algebra check.

~~~sh
python3 -B verify.py
python3 -B algebra.py
python3 -IB replay.py
~~~

The [verification output](verification.txt) shows the starting-box contraction test at the final time and the global angular checks. See Sections 4–6 for the analytic starting estimates and the exact tests implemented. The symbolic check tests both derivatives of the potential, the linear cancellations and the fourth-root identity. It does not validate the shooting computation.

## Reproduce the finite trial

The [N=2 trial](submission/N2.json) uses a single piece and 20,000 radial segments. NumPy 2.3.5 and SciPy 1.18.1 were used to make it. To regenerate it, supply a new output directory. To check the pinned file use the authorized OpenPhysics-Bench Problem 35 checker, substituting its path below.

~~~sh
python3 -B generate.py new-submission
cmp submission/N2.json new-submission/N2.json
RSI_CHECK_PROCS=4 python3 -IB CHECKER_PATH/check.py submission
~~~

The [local output](check_output.txt) gives 1.2565571879612358 as a lower bound, built-in record table, milestone L3 and 3.4369 points for this single cell. The upper theorem puts this input within 1.631e-9 of the best continuous radial value. Different numerical libraries may change the sampled radii slightly. The checker judges the submitted file only. Other particle numbers and overall trial records are outside this claim.

[Sources and scope](sources.md) · [Development notes](log.md) · [Selected technical actions](actions.jsonl)

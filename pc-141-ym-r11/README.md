# PC-141 · YM-R11 · Verification guide

The [proof](proof.md) establishes a relative approximation theorem and a sufficient two-cube test for the gap in [YM-R11](https://openrsi.foundation/openrsi-physics/#yang-mills/YM-R11). The finite input remains unevaluated for the physical action.

Run the following in this directory with assertions enabled and the Python 3.9 or newer standard library.

    python3 -B check.py
    python3 -B steps.py
    python3 -B cross.py
    python3 -B physical.py

* [check.py](check.py) tests the character expansion in two ways, normalization at both central elements and truncation budgets. [Output](checks.txt).
* [steps.py](steps.py) checks 512 inequalities, the tail transition and a two-level comparison example. All decisions use integers or exact fractions. Ordinary decimal values are display aids. [Output](steps.txt).
* [cross.py](cross.py) independently implements the scalar iteration using direct bisection of the condition on the eighth power, with an additional upward rounding of the cost. The top search endpoint 4/5 is checked at every step. [Output](cross.txt).
* [physical.py](physical.py) bounds the constant one-link eigenvalue and quantifies the loss in replacing a high-power trace by the first trace. [Output](physical.txt).

## Internal checks and limitations

Multiplicity matters. The directional estimate propagates a bound for the sum over all excited states. Merely applying the same bound to the first excitation would leave the free energy uncontrolled. The update subtracts a power, so both terms must be evaluated at the same upper argument after proving monotonicity. A second implementation checks the same ceilings with different rounding. Neither code substitutes a calculated value of the physical partition function for the hypothesis.

For a scalar two-level input the new sufficient condition succeeds in a regime where the earlier discrete recursion fails. The parameter called a defect in this comparison is one minus the total purity. The error bound for discarded representations concerns a different quantity. The scripts also exhibit failure of an unshifted odd Taylor truncation to preserve positivity and loss of the vacuum normalization at fixed degree.

There is no project checker for PC-141. The calculations do not independently certify the mathematical argument, priority, the finite input or a continuum gap. See the [research log](log.md) and [technical verification record](trace.jsonl).


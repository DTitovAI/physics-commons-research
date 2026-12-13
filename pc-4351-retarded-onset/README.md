# When the ordinary retarded diffusion tail must wait a thermal time

Denis Titov (Independent researcher) · [PC-4351](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4351)

Proposed written answer to the sufficient-conditions alternative. At 5% relative tolerance or better, the onset of the *retarded* response is bounded below by $1/100$, $1/16$, $1/8$ or $1/5$ times $\hbar/(k_BT)$ in dimensions 1, 2, 3 or at least 4 respectively. The symmetric dynamic correlation may be nonnegative, or the negative part may satisfy the weaker weighted condition in the [theorem](proof.md). No universal implication of this condition from locality alone is claimed.

The proof combines detailed balance with an arcsine average of a logarithmic kernel. It only fits the retarded tail. Section 4 includes a static sufficient test, a finite observation window and a spectral example showing the limitation of positivity in frequency alone. See the [source comparison](proof.md#5-relation-to-earlier-results).

## Reproduction

In this directory with Python 3.9 or newer, run

~~~
python3 -IB checks.py
python3 -IB diagnostics.py
~~~

The [rational checks](checks-output.txt) certify the constants. The [floating-point diagnostics](diagnostics-output.txt) separately test the kernel transform and comparison. For the five auxiliary algebra lemmas in a Mathlib project use

~~~
lake env lean Onset.lean
~~~

Adjust the source path as needed. See the [Lean report](lean-report.json), [work log](log.md) and [technical selection](trace.jsonl). The integral argument and the physical scope require mathematical review. There is no official checker for this problem.

# How much probability can come from two clicks in the same detector?

**Problem 91 · partial result.** The total probability from exact bunched Bell heralds is less than 231/2000 (11.55%). The subclass whose four input moduli agree in each counted detector has sharp total 1/9. Neither assertion concerns the unrestricted sum over both types of heralds. See [proof](proof.md) and [prior work and checks](review.md).

The argument tests each successful row in the inverse of the common retained Gram matrix. A weighted sum and two bounds at a change of slope reduce the unrestricted bunched estimate to two scalar variables. Equal intensities also force an overlap between different successful detector rows.

Run the following in this directory with Python 3.12, assertions enabled. Only the last test uses NumPy.

    python3 -I -B bounds.py
    python3 -I -B crosscheck.py
    python3 -I -B stress.py

Compare with verified.txt, crosscheck.txt and stress.txt. The first two programs verify the scalar exclusions, the third is a numerical diagnostic. The official Problem 91 checker, run with this submission directory, certifies only the 1/9 circuit. Its L1 output with score zero is in check_output.txt. It does not grade the upper bounds. No Lean certificate is claimed.

The [log](log.md) and trace.jsonl contain selected technical development records. SHA256SUMS covers all other files. Text and data CC BY 4.0. Code Apache-2.0.

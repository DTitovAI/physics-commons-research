# PC-224 · Certified pion amplitudes near the dispersive D-wave targets

A quartic crossing-symmetric amplitude satisfies the stated five low-wave tests on 16 ≤ s/mπ² ≤ 100. The displayed family violates full unitarity at s/mπ² = 5. [Independent test](test_full_unitarity.py) Four further rational amplitudes prove a rectangle of attainable threshold values, with independent variation of the two D waves. The center matches the two dispersive values exactly over rational coefficients. An arithmetic obstruction excludes equality over the finite-decimal basis.

- [Proof, constraints and literature](proof.md)
- [Decimal benchmark output](check_output.txt) and [submitted center](submission/amplitude.json)
- [Five rational models](family), [interval results](family-verdict.json) and [redacted tool trajectory](trajectory.jsonl)

Use Python with NumPy, SymPy, python-flint and CVXPY/Clarabel. Run the original PC-224 checker on the submission directory for the decimal result. Run `python3 verify_family.py /path/to/original/check.py` for the rational witnesses. Run `python3 exact_threshold.py seeds/center.json --out /tmp/pc224-reproduction` for exact reconstruction and the degree-eight congruence. The four vertex starting points are also provided. Use `fit.py --degree 4 --additional --conjugate --out /tmp/pc224-candidate` for the center's numerical search. The 41 grid points only propose amplitudes; the original interval calculations establish the continuum assertions. [Physics Commons PC-224](https://openrsi.foundation/openrsi-physics/#commons/p/PC-224)

Original research materials by Denis Titov, CC BY 4.0.

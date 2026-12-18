# Work log for PC-10067

Dates refer to UTC. The accompanying technical record timestamps individual operations.

## 2026-12-18

- Checked the public statement, community listing and titles and bodies of earlier submissions. The card asks for an explicit spectral test. No checker is specified.
- Compared with the semialgebraicity result of Ahiable, Kothakonda and Winter, the APPT test of Hildebrand and the qubit result of Johnston. Absolute PPT is a necessary screen in the higher-dimensional problem.
- Goal is a specified list of tests on the spectrum, with no call to a separability oracle. Test the trace-form construction from our PC-11107 against the extra quantifier. Use strict violation of block positivity of a test direction or strict separation of a spectrum to avoid boundary losses. Check whether the same margin admits short certificates before expanding the full test.
- Fixed the phase ambiguity by maximizing a determinant over column phases. The stationary equation eliminates the diagonal of the Cayley parameter. A repeated negative pair shows why a bare determinant test is invalid. Added a shift variable and a nonzero compression discriminant imposed on the open witness search.
- Lifted the inner critical signature test to the outer sign cells. The weighted count uses a squared product to remove points on the coordinate faces. Full parity inversion would be expensive, so the second step uses small-bias field masks and integer rounding. Derived the degree and count estimate and a separate grid-based linear approximation.
- Ran python3 -B check.py with SymPy. The small examples exercise signatures, critical cells, prefix recovery, Cayley inversion and a repeated spectrum. The first complex matrix comparison used unexpanded expressions. Expanding the entries before testing exact equality fixed it. The final output is in checks.txt.
- Ran lake env lean Bounds.lean. Rewrote an unavailable notation lemma as an explicit order expression and reran successfully. The checks are auxiliary.

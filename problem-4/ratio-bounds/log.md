# Work log for the mathematical supplement

6 December 2026. The original issue treats weight three and a cell dimension bound. The present work examines the remaining weight-four route. Each claim follows from the stated Pauli commutations before imposing stabilizer constraints.

1. Extended the folded path argument by retaining the folds of finite cycles. For a unit side, compared both endpoint parity choices on the parallel edges. Counting all orbit supports from a basis gives the strict ratio bound for this geometry.
2. Represented all crossing restrictions of the eight-mode cube by face matrices. Used their rank and the physical endpoint dressings to obtain the restricted cube obstruction.
3. Separated data and auxiliary contributions in the absence of nonendpoint data letters. Computed incidence ranks over the Laurent fraction field. Checked the finite-lift equality cases and the independent-period obstruction explicitly.
4. Ran `python3 -I verify.py`. The output is saved in `verify.json`. The finite checks are supporting tests only. Separate exploratory SAT searches included spectator letters and paired parities. They did not yield a target witness and are not invoked as evidence for the theorems.
5. Compared the scope with the references in the README. These claims are submitted for mathematical review. The original example at ratio two is unchanged.

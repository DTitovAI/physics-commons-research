# Research record · YM-E10

All dates and times in the technical record are UTC. This is a selection of the work, not an exhaustive run log.

- 2026-12-26. Compared the public problem, the dependency graph and the submissions index. The 84 node identifiers and dependency sets matched the previous registry. Reviewed the separation construction and the earlier stationary and finite-window tests. A moving null direction in a family of projections defeated a proposed componentwise test.
- Tested a two-probe matrix at times zero and one, a projection mixture in dimension 512 and a marker with an off-diagonal component. Running `python3 -I -B check.py` gave mixed defect −11/64 and selected defect 1/16. The covariance penalty was attained. A squared marker polynomial recovered the whole matrix, but one isolated example does not handle a point of zero mass.
- Compared the varying phase responses with graph recovery and polynomial concentration methods. A filter based on a lower mass bound costs a logarithmic factor. A powered trigonometric kernel uses an upper mass bound to sum the radial shells. Checked both filters with exact radial moments for parameters 4, 8 and 16.
- Interpolated the inner distribution outside the selected region in the squared marker coordinate. A symmetric switch matches all odd powers as well. A direct matrix enumeration matched 161 strings and detected the intended failure beyond the order cutoff.
- Compared with the increasing time polynomials in the earlier stress test. A signed filter cancelled the quadratic contamination, but then gave a false zero for a law with selected low fraction 1/9. Restricted the optimization in (9) to squared polynomial weights.
- Repeated the script with the additional cases. The exact output is in checks.txt. The written proof is the basis for the all-order results. The public technical selection includes intermediate versions as well as the final ones.

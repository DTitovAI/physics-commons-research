# Development notes

[Selected UTC record](trace.jsonl) · [Final proof](proof.md) · [Comparison and counterchecks](review.md)

The selection includes source retrieval metadata, grouped scientific checkpoints, exploratory programs and outputs, file versions and the final checks. The first topic screening preceded this record. Some searches and work between checkpoints are summarized. Local paths are masked where present. Use the final files for replay.

1. Compare the two-dimensional argument and the three-dimensional flat-patch proposal. Use their normal formula, invert the tangential entry and work with scaled tangential traction. Keep the sign of the slip work by a pressure penalty. Use a lift of the data when testing the full work at the axis.
2. Explore localization and the scalar potential outside contact. Differentiating the obstacle would require care with the original fractional data. For rotations, circular averaging localizes the mixed defect to one point and the work inequality rules out an atom there.
3. For general data, parameterize pairs along lines. The signed rank on each line is uniform. Its absolute mean alone gives a factor of one half. Retain the mean traction on that line, use Fourier slices and impose one more inequality from the slip direction after taking densities of the defects.
4. Explore the resulting quadratic bound with NumPy and SciPy. The first run lacked SciPy. Repeat with SciPy 1.16.3 available. Two consecutive runs in the record use the same program with different library availability. Numerical optima and optimizer stopping flags have no proof role. Choose rational parameters, replace square roots by affine bounds and verify both determinant inequalities in Bernstein form.
5. The second-grid replay first indexed the two coefficient axes in reverse. Correct the indexing. Use the endpoint at which omitting directional work actually breaks the certificate for the negative control. The final exact replay and independent numerical tests passed. The proof constants stayed fixed.
6. Check the limit with rough data, the order of the cutoff limits, orientations, degenerate slip, the behavior of radial tractions and the failure of a uniform directional extension to all friction caps. No full solution is claimed.

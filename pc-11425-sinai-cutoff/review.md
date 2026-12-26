# Internal review of PC-11425

**Primary risk.** A stronger average expansion alone does not change the one-step bound for pieces cut at singularities. The functional in §2 has a positive coefficient on displacement, and its lower expansion factor has prefactor one even for a single leg. In reversed time the small cosine is on the cut preimage. Multiplying one equivalence constant at each step would invalidate the estimate. The conversion in §4 is on the complete descendant before its supremum.

**Attempts to break the argument.**

* Test a normal orbit with both minima achieved. The old factor is strict, but the new matrix estimate can be an equality. The explicit table in §5 realizes it. Recheck both the ellipse axes and the spacing of all translates.
* Make either angle nearly grazing. The determinant alone is unbounded. The radial derivative carries the arrival inverse cosine, which restores the projective estimate. The test program includes cosines down to one billionth.
* Try an onset of a linear pressure branch exactly at the old crossing. The strict positive margin there uses only the variational pressure. The upper pressure for the partition sums is used in the safe direction until the spectral construction produces the equilibrium.
* A tangent-line interpolation with vanishing step could fail. The positive margin and bounded slopes on an enlarged compact interval prevent this. Choose the small unstable regularity exponent after the large parameter in BD (4.1).
* Zero entropy of the minimizing periodic orbit is insufficient for the example. The protected third obstacle supplies a shift with cost per excursion bounded independently of the length of the preceding run. Its entropy per excursion diverges at dilution.

**Extent.** The result is proposed for the exact cutoff and hypotheses of Demers and Liverani, Problem 8.3. The argument imports the unchanged parts of Baladi and Demers. In particular, the analysis assumes their finite-horizon condition even for the construction of leading eigenvectors. The compact intervals may require different spaces. Whether every table has the whole positive axis as an analyticity interval is outside the endpoint claim.

**Reproduction.** The finite checks in [check.py](check.py) exercise the algebra, geometry and endpoint conversion. They do not certify the spectral proof. No independent referee decision is implied.

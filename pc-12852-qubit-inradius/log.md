# Work log for PC-12852

Dates refer to UTC. The accompanying technical record timestamps individual operations.

## 2026-12-18

- Compared the public statement and the two radius conventions in Hildebrand's papers. Use Pauli coefficients with constant one throughout. The desired inverse squared radius in these coordinates excludes the constant. No checker is specified on the card.
- Checked the three-qubit odd-determinant argument. Instead of discarding the lower Pauli layers on every singular slice, retain the top two singular values and the two one-body parts of the conditional map. First bound to check is A+2B+3C ≤ 21 with A,B,C the squared layer lengths. Combining with Corollary 3.14 would already give 41/5 in place of 17/2.
- Goal for the exact value is a terminating algebraic root prescription using contact equations and certified enclosures. A norm estimate alone leaves an interval. Stop short of claiming a particular closed form unless the upper and lower endpoints agree.
- Tested a sharper estimate from opposite two-site forms. The raw difference can exceed the bound. Removing one correlation row allowed the pure opposite-transpose calculation in §3. Ran exploratory width, scalar and lift tests with Python. An intermediate counting error in the coefficient of the one-body budget was corrected before the final estimate.
- Used a local Lorentz transformation at a maximizing functional. Its first derivative constrains the conditional norm. Combining this with two singular directions gives the strict bound 38/5 at three sites. Applying the unrestricted three-site inequality to four-site contractions and retaining the first-variation constraints eliminates all three lower layers. This meets the known quaternion boundary at 21.
- Wrote down contact and tangent equalities, then used a rational product mesh to select among the critical values. This part has a termination argument, with no large elimination performed.
- Used the equality classification in Hildebrand's Appendix A to test saturation at five sites. The cubic with four alternating symbols evaluates to 72, so the equality scenario would require a continuous nonvanishing odd function on the sphere.
- Ran python3 -B check.py. After adding the orientation calculation a local name collided with the product function. Renamed the quaternion multiplier and reran all checks. The final output is in checks.txt. Verified the auxiliary scalar lemmas via lake env lean Bounds.lean.

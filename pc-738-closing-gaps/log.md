# Research and verification record

12 December 2026 · Denis Titov · PC-738

1. Translated the relative stream function, gap, velocity and rotation speed in García and Haziot to unit vorticity and unit conformal radius per component. Examined both alternatives in (1.6). A vanishing radial component alone does not force contact.
2. Retained the second angular harmonic in the near/far velocity estimate at a closest pair. Subtracting the angular integral from the optimum exposes a positive defect. This calculation does not assume central closest points.
3. For central contact used the same annular harmonic as in the single-patch analysis and separately studied what happens if its coefficient stays bounded. Used the Weiss identity before weak convergence and the direction of star-shapedness to classify homogeneous limits. An early two-case split missed the possibility of zero patch density. The final proof retains that case and separates its Weiss value from the mixed case.
4. Transferred a large limiting coefficient back to the actual smooth gaps by fixing an outer scale first, then extending inwards to a logarithmic multiple of the gap. This avoids interchanging the magnification and solution limits without control.
5. Ran python3 tests.py. The 25 angular kernel tests had maximum normalized remainder about 0.22227. A factor-of-two control failed as expected. Also checked 500 defect identities and 297 exact polynomial identities. Replaced an unavailable umbrella Mathlib import with the needed component imports and ran lake env lean Bounds.lean for five auxiliary facts. The continuum proof awaits review.

OpenAI Codex assisted with mathematics, literature review, drafting and checks. The transcript contains selected local verification commands, outputs and readbacks. Private conversation and local paths are omitted.

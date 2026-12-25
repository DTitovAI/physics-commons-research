# Derivation record

The selected dated events are in [trace.jsonl](trace.jsonl). The order below follows the argument.

1. Put the divisor in a Hermitian bundle. Matching the quadratic part of the frame weight fixes both the Gaussian scale and the density factor in (2).
2. A fixed disk in each chart gives the lower bound. Average over slightly larger geodesic balls to prevent any dependence on choices of axes or chart frames.
3. Use plane polynomials on a large disk to feed coordinate squares. Take the translating center uniformly in a smaller disk with a buffer for enlarged tiles. Correct by a holomorphic exponential before cutting to avoid an error depending on the translation.
4. A moment of order below one cannot be handled by a norm triangle inequality. Apply the localized weighted estimate from the method in [PC-12332](https://github.com/OpenRSI-Foundation/physics-commons/issues/7289) separately on unit balls. Retain its exponential weight in the small power. The proof includes the analytic estimate.
5. Check the powers and deduce the rates by taking the disk and surface limits in a specified order. Test the exact Gaussian translation and local chart factors against the round sphere. Check planar convergence separately by translated disk averaging.

The record includes selected original technical command segments, associated outputs, source metadata, notes and file snapshots. Personal paths are excluded. It is a partial record.

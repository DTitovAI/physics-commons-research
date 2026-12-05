# Research log, 5 December 2026 UTC

The public PC-787 entry and the primary papers were reviewed first. The fixed model compares an initial state with its energy-diagonal version. We used the published monomer Hamiltonian and developed an independent optimization over initial states, with a second calculation restricted to the entrance plane.

The unmodified checker accepted the submitted pair of resolution parameters with A/L3. Its SHA-256 was 5c107b717d4c7d84f16eb454bbd5445ee052f2a97071a6e63bc8793b80962eb7 and its records file was 32bde7f486326bda2051fa137afbd03ce34b61b0bcbdfc3c3e658ef9fbefab2a. We matched both files to their Git blobs at the pinned dataset commit.

A verified eigendecomposition in Arb, adaptive time subdivision and a global second-derivative bound gave separate enclosures for gain and loss. The initial entrance gain enclosure straddled zero because the value at zero is exactly zero. We then certified the negative short-time derivative and proved strict negativity with a linear margin over the entire window. A SciPy forward solve reproduced the five representative nonzero extrema.

The literature comparison included the model, general coherence witnesses, a classification of coherent enhancements and recent microscopic simulations. No identical full-window all-input enclosure and entrance-subspace sign theorem was found in those sources. The public issue index had no earlier issue with this problem number or matching FMO title at the duplicate check. No claim about naturally prepared states is made.

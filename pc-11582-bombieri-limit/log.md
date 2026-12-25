# Derivation record

The dated technical events are in [trace.jsonl](trace.jsonl). This note describes how the steps fit together.

1. Compare the squared norm on the sphere with the geometric mean and check the conversion from the unsquared constant in Etayo's question.
2. Use the scaled local projection estimate also appearing in the earlier [PC-12332 work](https://github.com/OpenRSI-Foundation/physics-commons/issues/7289). The needed input is a right inverse on the target sphere. Neither covering nor separation is invoked.
3. Copy a source chart by rescaling the coordinates, rotating the source at random. This makes both its energy and its log mean accessible without knowing the extremizer. Keep the rotation coherent within each tile.
4. The cutoff section itself has a divergent log integral. Add a circular Gaussian polynomial after projection. Its one-point variance is constant, allowing a Lipschitz bound on the smoothed integrand and a separate seam estimate.
5. Balance four losses, check both orders of the degrees and test exact low-degree normalization. Compare the claim with the open question. The finite checks do not assign a value to the unknown limit.

The technical file contains selected original call segments, outputs, source metadata, notes, and file snapshots. It is partial and omits personal paths. The ordering of this exposition is thematic.

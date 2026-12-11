# Research and verification record

On 11 December 2026, the public PC-7064 statement and the scope of its formal target were compared. Earlier work on local topological quantum order, boundary factorization, finite transfer length and the [related Commons discussion on frustrated Hamiltonians](https://github.com/OpenRSI-Foundation/physics-commons/issues/328) was consulted. The published criteria and their attributions are discussed in the manuscript.

The four-leg contraction was checked by exact enumeration over all 6,561 exterior assignments of a square plaquette and on 80 deterministically sampled annulus assignments. An exact matrix element establishes noncommutation of the perpendicular terms. For crossed chains, a separate construction of the two-site image from its columns was used for the finite spectra. Direct partial traces, rational transfer powers and exact matrix elements test both examples.

The proof of the uniform gap uses an operator inequality. Boundary independence and its failure in the second family are established for all sizes in the written argument. Lean checked the internal-edge cancellation, a scalar angle estimate and the two-step matrix identity. The local replay and source records are in [trace.jsonl](trace.jsonl).

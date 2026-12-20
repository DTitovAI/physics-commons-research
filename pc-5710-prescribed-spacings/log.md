# Development record · PC-5710

Work assembled 2026-12-20 UTC. [Technical records](trace.jsonl) are selected research notes, file versions and tests with recorded UTC times, including an implementation correction. The first formulation of the sampling subproblem and some exploratory calculations predate this selection. This is a partial technical record.

1. Compared the card with the earlier [clock-chain submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/2572). Matching spectra alone was already known. Targeted a full visible spectral sector with controllable spacings.
2. A shift gives a Poisson ramp for a flat vector. To keep two such directions local, peeled alternate ends of an interval. Compressed traces on the remaining intervals give a discrete inverse. A quantitative moment argument keeps the diagonal change small.
3. Replaced a random clustering argument by deterministic subdivision. Attached the rest of the cloud through a tail and used support invariance to certify the physical stationary sector. Added detuning and dephasing. Separated the memory test from the value at a single scaled time.
4. Incorporated the earlier two-copy sampling calculation. Tested narrow, broad and fixed-width windows. Checked necessity for irregular sequences and supplied a comparison with identical spectra using two XY rails.
5. Fixed an ordering mistake in the unnormalized contrast code after the first orthogonality assertion caught it. Ran both diagnostic scripts. See [review](review.md) for limits, source comparison and specific risks.

All estimates and proof steps are in the final Markdown files. A draft in the records is superseded by the corresponding final file.

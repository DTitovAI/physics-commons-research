# Development log

The UTC events in trace.jsonl select technical source downloads, file versions and calculations. This is a partial record. Some searches, explorations and editing steps are omitted.

* Compare the different placements of Gibbs powers in the spin-chain and four-point literature. Resolve the two positive squares into a common measure of transition strengths. Check whether a large energy transfer can change the small-signal rate by applying imaginary-time evolution to the individual local probes.
* Use finite-range commutator histories in one dimension to extend the small-strip estimate to every fixed imaginary time. Optimize the resulting logarithm bound. Separate the fixed-temperature statement from questions about changing the temperature.
* Keep both boundary values of the regulated four-point function. Apply the thermal convolution to its positive and time-ordered components. Test the proposed rate constraint with an explicit hopping model, then add static correlations that affect only the conventional leading rate.
* The initial finite-system calculation compared the convolution of one boundary to a real central value and failed. A second check exposed the imaginary-time sign convention for the individual edges. Compute the two spectral sums with the corresponding signs and average as in (5). The resulting direct traces, convolution and derivative checks passed at 16 settings.

The [scope note](review.md) lists the source comparisons and remaining limitations.

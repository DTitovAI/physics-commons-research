# Technical work log

13 December 2026, UTC. See [trace.jsonl](trace.jsonl) for technical records, file creation and checks.

1. Compared the catalogue target with the normalized trace results of Chen and Lucas and Shou et al., and the finite-temperature question in the Chen, Lucas and Yin review. The public package requests returned HTTP 401. Used the public problem statement and scope. Checked issue 474 for the different Schatten problem.
2. Tested what clustering alone yields. The available interval decay exponent need not be summable. Also, differentiating the Gibbs pressure controls a tilted partition function in the wrong direction for ordinary measurement tails. Derived the entropy comparison with two isospectral states. Used it to bootstrap the variance bound by clipping sums on separated subintervals and discarding a narrow central strip.
3. Centered a block on the two sides of a single cut and separated local basis labels before clipping. Established the projection comparison using only short imaginary times. Used the same local estimate for successive real-time probe insertions.
4. A fixed velocity multiplier at every scale would accumulate. Used contractive projections onto enlarged intervals and varied the scale ratio so the overhead above logarithmic block size has finite product. The cost at the transition scale remains logarithmic to the power 3 minus alpha. Removed long blocks only near the selected interval to keep the Gibbs error independent of the chain length.
5. Ran python3 -IB checks.py with NumPy on nine finite systems, with 36 tilts and 27 time samples. Ran python3 -IB scales.py on 214779 touched edge instances and 99 rational exponents. Ran lake env lean Chain.lean to check seven scalar lemmas. The clean Python replay and second local Lean run agreed.
6. The requested review covers the near-linear theorem. Strict linearity is unresolved. No full formalization or official score is claimed.

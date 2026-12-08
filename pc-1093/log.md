# PC-1093 · Research and verification log

8 December 2026, UTC. Selected record of AI-assisted mathematical work.

- 17:25–17:26. Identified the maximum channel comparison in the catalogue. The homogeneous guide is straightforward for a longitudinally invariant index by transverse form comparison. A factorization through that many forward amplitudes would already impose a key part of the desired result on a variable guide.
- 17:35–17:39. Checked Miller's supplement, the Roadmap, work on interior band edges and the related project discussions [115](https://github.com/OpenRSI-Foundation/physics-commons/issues/115), [136](https://github.com/OpenRSI-Foundation/physics-commons/issues/136) and [129](https://github.com/OpenRSI-Foundation/physics-commons/issues/129). These address different bandwidth or input problems. The present calculation is at one frequency.
- A low-order Bragg coupling alone did not give an extra channel. Placing a one-sided layer next to a node of the second transverse harmonic gives shifts of orders $w$ and $w^3$ and an off-diagonal of order $w^2$. Balanced the parameters to get crossings on two different scales. Switched to Dirichlet confinement with a fixed common reference. Used a uniform bound on the full complement to avoid drawing conclusions from a three-mode truncation.
- 17:39–17:41. Ran **python3 -I modes.py** with 20, 56 and 144 Fourier basis elements. The two positive wavenumbers were near $7.12\times10^{-10}$ and $8.97\times10^{-9}$, with opposite longitudinal currents. Used analytic detuning to avoid loss of the tiny cutoff difference. Ran **python3 -I verify.py**. Exact contour error products are bounded by $5621/10000$ and $13024/15625$, both strictly below one.
- 17:41–17:42. Checked the stronger frozen-cut reading separately. A high-transmission superposition necessarily has positive net closed-sector flux in such a decomposition. The matched Bloch transmission test permits this. The scope is stated in the proof and submission.

The [replay](trace/replay.jsonl) contains the final runs. The numerical comparison is illustrative. The infinite-dimensional reduction, energy flux and scope require mathematical review.

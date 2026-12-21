# Selected technical work log · PC-11717

21 December 2026, UTC. Times identify the associated records.

* 06:53. Examined the problem, the normalization of the plane-wave density and the mesh result of Beliaev and Muirhead. Extra zero crossings on grid edges by themselves charge small excursions even when no component changes. Switched to Taylor projection in the spectral variable, with a separate window estimate.
* 06:55. Checked the empty-circle argument in Ingremeau and Rivera. Replaced the area estimate for good centers by a difference-set estimate. Tested changing angular variances at a fixed probability cost. A scan with separate center-height bins indicated a lower bound around 0.0032.
* 06:57. Tested a truncated sum of Poisson weights and then separate rates for the Gaussian pairs. Positive parts taken after extracting coefficients made a large difference. Floating-point trials near radius 3.55 suggested testing 0.011. The exploratory scripts and selected outputs are in the technical record. The trial estimates are not used as rigorous bounds.
* 06:58. Ran `python3 -B check.py` with integer interval endpoints. The certified lower endpoint, rounded down to ten decimal places, was 0.0112126150.
* 06:59–07:02. Derived the space-time critical-zero estimate, including boundary tangencies, and the finite polynomial integral enclosure. Checked the normalization of the folded normal bins, the crossing factor and the counting of domains. A second double-precision implementation confirmed the arithmetic.
* Final checks. Compared public problem cards, listed contributions, and open and closed solution submissions. Repeated the verifier. The corresponding outputs and times are in [trace.jsonl](trace.jsonl). The trace is a selected technical record. Some searches, intermediate versions and output are omitted. Private data are excluded.

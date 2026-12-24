# YM-E3 | A directional test for the 3D SU(2) transfer

[Statement and proof index](proof.md) · [Earlier work](5-comparison.md) · [Internal audit](audit.md)

On periodic three-dimensional boxes, a bound on one directional log defect at one lattice size implies a quantitative lower bound for the full transfer spectrum on every larger spatial rectangle. For $s\ge20000$ the certified input is relaxed from 0.1301 to 0.13285. At the former input the lower guarantee for $s\,m_{\rm lat}$ increases from 0.000084 to 0.14. The starting inequality itself remains unproved at the required continuum scales.

[Two scalar readings](1-ratios.md) isolate the nonvanishing issue. [Moving endpoints](2-growth.md) and [rational bounds](3-certificates.md) give the uniform finite estimates. [A second temporal period](4-limit.md) controls the contamination of separately centered readings and gives a conditional implication for a specified Wilson-matched local reconstruction. This is a partial result for [YM-E3](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E3/). There is no claim to have constructed the continuum field or solved the four-dimensional problem.

## Reproduce

Use Python 3 with assertions enabled, no external dependencies. From this directory run

~~~sh
python3 -I -B lags.py
python3 -I -B paths.py
python3 -I -B rates.py
python3 -I -B periods.py
~~~

[Recorded results](check_output.txt) · [Manifest](SHA256SUMS) · [Work record](log.md) · [Selected technical actions](development.jsonl) · [Snapshots](history.jsonl) · [Check runs](trace.jsonl)

The seven rows of the numerical certificate use exact rational bounds. All other examples test the arguments and scope. There is no official numerical checker for the continuum claim.

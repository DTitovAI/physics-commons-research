# PC-2621 · Subleading surface counts and partly detached bands

Denis Titov · Independent researcher

Proposed partial result for [PC-2621](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2621). This develops [#340](https://github.com/OpenRSI-Foundation/physics-commons/issues/340) and transfers a local-walk test from [#1903](https://github.com/OpenRSI-Foundation/physics-commons/issues/1903). No public checking program is specified.

* [Theorem and proof](proof.md). With a uniform contour bound the eventual algebraic count in open boxes is exactly multi-affine with integer coefficients. Local walks give certified rounding and contour moments. Vanishing tangent projectors bound the localization depth and rank.
* [Explicit asymmetric band](bands.md). The threshold of each transverse outlier at width $M$ is $s=1+1/M-u$. The limiting global gap is $(s-1)^2/s$ for $1<s\le2$. It is zero for $1/2\le s\le1$ even though a positive proportion of the horizontal labels still carry an outlier.
* [Varying phase centres and other codimensions](gauge.md). A rational realization changes the physical surface momenta with energy. The added extensive sectors are accounted for.
* [Matrix transfer](transfer.md). Noncommuting normal hopping blocks and regular spectral arcs, with explicit conditions. [Review](review.md) gives limitations, literature and attempts at falsification.

## Local checks

Run from this directory with Python, NumPy and SciPy. The rational test needs only Python 3.

~~~sh
python3 -I -B exact.py
python3 -I -B check.py
python3 -I -B blocks.py
~~~

[Checks](checks.txt) include a comparison of complete small spectra, left and right residuals, an exact threshold and a second reconstruction via exterior powers. Floating-point tests are diagnostic. [Work log](log.md) and [selected technical record](trace.jsonl) accompany the proof.

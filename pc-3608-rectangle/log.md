# Work log (UTC, 2026-12-25)

* 05:34. Read the problem and the cited optical context. Moved to squared frequency and tested a rectangular image constraint. The plan was to integrate a harmonic-measure comparison along the negative ray.
* 05:35–05:38. Checked the stated open question and compared with earlier extremal and passivity results. Derived the four real prevertices and a scale determined at the image of infinity. Extended the harmonic measure by one on the obstacle. To avoid an endpoint hypothesis, used larger test boxes.
* 05:38. The initial spectral test failed an assertion on a real-axis ratio. Corrected the primitive to log((b-x)/(a-x)). The total bound and proposed map were unchanged. Repeated the test on three bands including degenerate parameter values.
* 05:39. Wrote the proof, including uniqueness and regularization. For [1,2], D=1, A=3/8 the error is approximately 0.2121820110 versus 0.3 from endpoint mixing.
* 05:41. Extended the test to recover the on-band real part independently by integrating logarithmic layers. At the finest resolution the worst absolute difference among nine points was below 0.000000021. Full numbers in checks.txt.
* Reproduction in the material directory uses the command below. The accompanying event selection records technical steps and intermediate outputs, including the failed ratio test. The problem specifies expert verification.

    python3 -I -B check.py

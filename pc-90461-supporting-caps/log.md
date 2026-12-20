# Technical work log

2026-12-20. All times are UTC and refer to records of work.

* 06:51–06:52. Retrieved the public statement and the Hovsepyan–Vogelius and Kolountzakis–Spyridakis preprints. Checked the real crossing and the distinction between a slice profile and the shape of the boundary.
* 06:56. Replaced the strictly convex argument by a signed combination of the cosine integral and its derivative. A triangular profile shows the remaining equality case is real. The identity forces lattice slope changes and a thin cap.
* 06:58. Compared public listings and existing issue titles and bodies using `python3 -B work/compare.py`. No matching solution was found at this check.
* 07:00–07:01. Developed the supporting-point rescaling argument, retaining the condition that local exterior access holds up to a null set. Examined free boundary literature and the Weiss functional. Derived a separate two-frequency width test by superposing interval transforms.
* 07:03–07:04. Estimated both tangential derivatives by arclength differences and obtained a quantitative lower bound. Wrote out the growth estimates, the sign-free angular argument and the example with an oscillatory asymmetric width.
* 07:08. Ran `python3 -B check.py`. Seven independent hinge quadratures, a double-zero example and three curved-domain comparisons passed. The computed double-width threshold is about 8.986819.
* The [technical record](trace.jsonl) contains selected dated operations, text, code, and test output. Searches, intermediate edits and exploratory calculations are only partly recorded.

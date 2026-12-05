# PC-224 · An attainable D-wave rectangle in a finite-energy, low-spin pion relaxation

Four rational quartic amplitudes realize the corners of the D-wave rectangle $[.00145,.00205] \times [.00011,.00023]$. Convexity fills the rectangle under the stated five partial-wave and three tail tests on $16\le s/m_\pi^2\le100$, the two Adler brackets and three threshold inputs. Every member violates full unitarity at $s/m_\pi^2=5$. The proof states the specific low-energy inputs and the scope of the conclusion. [Theorem and proof](proof.md)

Run `python continuum.py` from this directory with Python 3.12, python-flint and SymPy. The public program verifies all five rational models, including the center, throughout the energy interval. Run `python test_full_unitarity.py` for the sign test at energy five. [Step-by-step reproduction, versions and exact search commands](reproduction.md) · [Interval certificate](continuum-verdict.json) · [Search and reconstruction hashes](search-replay.json)

The rational center matches both target thresholds exactly. The proof also derives a degree-eight arithmetic obstruction for finite-decimal coefficients. The submitted 19-term decimal center was replayed separately. [Submitted decimal model](submission/amplitude.json) · [Benchmark output](check_output.txt) · [Author computation record](trajectory.jsonl) · [Physics Commons PC-224](https://openrsi.foundation/openrsi-physics/#commons/p/PC-224)

Original research materials by Denis Titov, CC BY 4.0.

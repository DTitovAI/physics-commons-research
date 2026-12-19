# PC-90309 · Three separated intervals with certified connections

Denis Titov · Independent researcher · Partial result

For [the path connectivity question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90309) I obtain a necessary and sufficient cubic and quartic test at reversal-fixed lenses. Holding positions and common inner mass fixed, there are at most four intervals of common outer mass giving 31 regular images. An exact rational example has three. Both gaps can be bypassed, and every interval in that example joins the component of the reported witnesses. At the previously published symmetric example I compute the entire section, a single interval. Global connectivity remains open.

The fixed-pair cubic and the routes from the two original examples to the symmetric point are due to [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2813). Our contribution starts with the remaining pairs and the section geometry. See [Jung](https://doi.org/10.5281/zenodo.25340120) for the underlying collinear problem.

## Files and replay

* [Proof](proof.md) and [binary length lemma](length.md)
* [Comparison with prior work, attempts to disprove the result and the box argument](review.md)
* [Work log](log.md) and [selected timed technical record](trace.jsonl)
* [Algebra and sign checks](check.py), [box tests](boxes.py), [rational centers](centers.json) and [saved output](checks.txt)

With Python 3.12.14 and SymPy 1.13.3 in this directory, run

~~~sh
python3 -B check.py
python3 -B boxes.py
~~~

The second script needs only the standard library. The printed integers and rational inequalities are the tests. Decimal endpoint labels, where present, are for orientation. The problem is listed for expert assessment. These are internal reproducibility checks. No official checker verdict, complete formal verification or independent review is claimed.

OpenAI Codex assisted with development, sources, computation, proof and drafting. The technical record selects source retrievals, file versions and checks. The log describes exploratory calculations and corrections. It is a selection and does not contain every search, temporary program or intermediate output. All recorded times are UTC. Earlier versions in the record are superseded by the top-level files.

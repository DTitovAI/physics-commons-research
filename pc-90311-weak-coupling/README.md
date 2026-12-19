# PC-90311 · Sharp counts for weak coupling and the exceptional binary ring

Denis Titov · Independent researcher · Partial result

For [the collinear image-count question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90311) I obtain sharp upper bounds of 34 for $(3,2)$ and 155 for $(2,2,2)$ as the first back coupling tends to zero, uniformly on compact sets of the remaining admissible data. For 155 the downstream two-plane ring locus in §4 must be avoided. When both couplings tend to zero the sharp uniform count is 125. The opposite single-coupling limit has an upper bound 159 under the stated no-ring condition. The proofs allow isolated singular limiting images.

This does not determine the global maxima or improve the global intervals reported by [Zhang and Cui](https://github.com/OpenRSI-Foundation/physics-commons/issues/2879). The proposed additions are the regime-specific upper bounds, matching constructions for three regimes and a classification of the exceptional curves. The question comes from [Jung](https://doi.org/10.5281/zenodo.25340120).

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

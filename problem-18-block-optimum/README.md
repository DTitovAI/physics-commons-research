# How far can the block comparison for Problem 18 go?

Denis Titov · Independent researcher

[Problem 18](https://openrsi.foundation/openrsi-physics/#task-site-percolation-square) · [Proof](proof.md) · [Prior results and scope](sources.md) · [Checks](notes.md) · [Work log](log.md)

**Claim for mathematical review.** The largest lower certificate in the specified deterministic exploration comparison with disjoint blocks of at most 16 sites and the prescribed rational format is $302622287/543514296$. The proposed advance is the upper bound over all block geometries, choices of contacts, core rules and admissible message cones. The numerical example was known. The physical critical probability can be bounded more strongly by other methods.

**Why this matters.** The checker awards its highest milestone for a bound of at least 0.560. If the argument is correct, no certificate of this form can reach that milestone. In fact any feasible bound of at least 0.556 forces the two-site geometry and all its contacts. Adding generators or raising the coordinate limits would still leave the same geometric obstruction. The proof uses a straight chain forced by the cone tests, layer cuts in periodic strips, exact crossing probabilities and a forced pair of messages on the surviving geometry.

## Reproduction

Use Python 3.10 or later with assertions enabled. The mathematical checks use only the standard library.

~~~sh
python3 -IB domino.py
python3 -IB strips.py
python3 -IB audit.py
python3 -IB interfaces.py
python3 -IB replay.py
~~~

* [domino.py](domino.py) verifies both rational cutoffs and all 18 events and compares the construction with [the certificate](submission/certificate.json). See [output](domino.txt).
* [strips.py](strips.py) enumerates interfaces, derives the edge budgets and checks the residual strips. See [output](strips.txt).
* [audit.py](audit.py) checks the histograms and uses a second connectivity algorithm without the final filters. It imports the original word generators. See [output](audit.txt).
* [interfaces.py](interfaces.py) rechecks the cutoffs in §§2–3 using inclusion–exclusion for the Gram matrix and colored tree isomorphisms. See [output](interfaces.txt) and [details](log.md).
* [replay.py](replay.py) checks the text edits in [the technical selection](trace.jsonl) without running commands from the record.
* To check the example locally, use the authorized [OpenPhysics-Bench package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/site-percolation-square) with the supplied submission directory. [Official program output from a local run](check_output.txt) confirms L3 and 31.8685. That program verifies attainability only. The evidence for the upper bound is the proof and the separate computations above.

The 16-site cap, disjointness and the quantifiers in the cone tests matter. This argument leaves open what happens with larger templates or different rules, including history-dependent comparisons.

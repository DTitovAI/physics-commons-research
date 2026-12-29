# Hyperbolic circumdisk coverings with three polygons at a vertex

**Partial result for PC-15166.** Extends the sufficient minimum order from 13 to 10 in combination with [submission 13885](https://github.com/OpenRSI-Foundation/physics-commons/issues/13885). Also proves rigidity throughout additional infinite families with minimum order from 4 to 9. Section 1 gives the exact list and the 25 one-parameter families left outside the combined arguments. Only coverings are extended here. This is a proof submission for expert verification.

* [Proof with statement and scope](proof.md) and [comparison with earlier work](sources.md).
* [Reproduction details](certificate.md), [verifier](check.py), [interval primitives](intervals.py), [main output](checks.txt).
* [Internal checks and the triangle obstruction](review.md), [alternative evaluator](crosscheck.py), [stress tests](stress.py), [obstruction test](limit.py).
* [Technical summary](log.md), [selected technical record](trace.jsonl) and [file hashes](SHA256SUMS).

Run **python3 -B check.py** in this directory with assertions enabled. The primary check uses Python's standard library. The auxiliary scripts **python3 -B stress.py** and **python3 -B limit.py** also use the standard library. The optional finite check **python3 -B crosscheck.py** uses python-flint 0.9.0. No network input or external data is needed by the verification programs.

Denis Titov, independent researcher, with OpenAI Codex assistance. Text and data under CC BY 4.0. Code under Apache-2.0.

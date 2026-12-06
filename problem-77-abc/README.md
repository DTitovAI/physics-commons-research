# Problem 77 · Chaotic tracer transport in the equal-amplitude ABC flow

**Denis Titov (DTitovAI), independent researcher.** AI-assisted research for [Physics Commons](https://openrsi.foundation/openrsi-physics/#task-frontier-abc-chaotic-transport). This is an extension of an already attained milestone. The [public D19 description](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-abc-chaotic-transport) reports a first-return shift and an entropy lower bound of 0.00507. The construction here was found independently from the ODE.

**Result.** On a compact invariant subset of two small patches, each return encodes one binary sign. Every two-sided binary code has exactly one realization there. A periodic word of length $n$ with $m$ plus signs winds $(n,n,2m-n)$ times. The time-one map of the flow satisfies

$$ h_{\rm top} > 0.043136289. $$

Every point of the triangle with vertices $(0.0622,0.0622,0)$ and $(0.0629,0.0629,\pm0.04)$ occurs as a mean velocity of an individual trajectory, measured in turns per time unit. The two-dimensional triangle lies in the plane $v_x=v_y$. These are existence results on a particular invariant set.

## Two levels of verification

- **Project checker.** [Level A, L4, score 100 locally](check_output.txt). It verifies four itineraries for return 32 with distinct loop windings. An Euler circuit in the two cross itineraries includes all 64 shorter transitions. The project checker supplies the geometric covering result. It does not calculate the entropy bound, test uniqueness or certify the triangle.
- **Additional proof for review.** [Graph audit](verify_graph.py) · [Second interval replay](replay.cpp) · [Derivation](proof.md) · [Enclosure details](intervals.md). The integer graph audit recovers the first-return graph. A separate implementation verifies all 612 covers and tests derivative cones. Thus the one-return conclusion uses both the fine graph and the derivative checks. The 32-return verdict alone would give a much weaker entropy estimate.

## Reproduce

Use Python 3.10 or later and a compiler with C++17 and signed 128-bit integers. Run from this directory. The independent checks require no external libraries or network access.

```sh
python3 -I verify_graph.py
c++ -std=c++17 -O3 replay.cpp -o /tmp/abc77-replay
python3 -B replay.py /tmp/abc77-replay
```

Compare to [graph_output.txt](graph_output.txt) and [replay_output.txt](replay_output.txt). The binary reads a simple integer stream produced by the Python front end. Use the front end for every check. The SHA-256 of the exact input is `bc2f5c16eaef1627586edac85c2ebf641d1f8bad15343077a344c7792ea185ba`.

Obtain the unmodified `task/check.py` under the [OpenPhysics-Bench access terms](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-abc-chaotic-transport/tree/52da453c5706fac729039fc290709562514374b7/task). Its Git blob ID is `08e0ca37ccf8a2050186b37880ba845dfb132d42`. No benchmark files are redistributed.

```sh
python3 -I /path/to/check.py submission
python3 -B controls.py /path/to/check.py /tmp/abc77-replay
```

Expected [official output](check_output.txt) and [negative controls](controls_output.txt). The full upstream run can take several minutes. The search is optional. [Work log and rebuild instructions](log.md) · [Redacted activity record](trajectory.jsonl).

## Sources and scope

- OpenRSI Foundation (2026), [OpenPhysics-Bench, Frontier Problem 77](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-abc-chaotic-transport), [Physics Commons](https://openrsi.foundation/openrsi-physics/#task-frontier-abc-chaotic-transport) and [D19](https://openrsi.foundation/openrsi-physics/#D19). Used for the task, verifier and comparison. The D19 summary was seen before the search. No prior solution, witness, trajectory file or author implementation was consulted.
- [Xin, Yu and Zlatoš](https://arxiv.org/abs/1601.02724), [Breden and Lessard](https://arxiv.org/abs/1704.03128) and [Graham](https://hexagonmath.org/pdf/2611.00854v1) give context on individual periodic or ballistic tracers. [Szumiński and Llibre](https://arxiv.org/abs/2609.17449) discuss periodic orbits and non-integrability. These sources were consulted for context only.
- [Zgliczyński and Gidea, Theorem 9](https://ww2.ii.uj.edu.pl/~zgliczyn/papers/wts/cov.pdf#page=11) and [Iommi, Jordan and Todd, Proposition 2.14](https://arxiv.org/pdf/1209.6542v3#page=11) give the covering and suspension principles used here.

The scientific source cutoff is 24 November 2026. No later scientific source is needed for the construction. The improvement concerns the numerical lower bound reported by D19. We do not assert a literature-wide record, the first proof of chaos, expert approval, or a higher score than D19. The code in this folder is offered under the [Apache 2.0 license](../LICENSE-APACHE-2.0.txt).

# Reproducing the five seven-party certificates

The masks and maps are in this submission. Form the five-cycle cyclic expression on A through E, adding the alternating sum over toggles C, E, F on AB, with sign positive at the empty toggle. Repurify the resulting six-party expression and add one more such term with the new G. In order, the tuples (exchanged terminal, first toggle, second toggle, conditioning block) are

~~~text
(A,A,D,BC)  (C,A,C,DE)  (C,A,D,CF)  (D,A,B,DF)  (D,A,D,BC).
~~~

The search screened disjoint, nonempty first and second toggles with a conditioning block of at least two terminals. It grouped candidates by incidence signatures, required distinct left labels, and rejected negative slack on unit and heavy stars. Cube constraints were encoded by a selector allowing one changing output bit on each edge. Each surviving seed was extended by looking for a pair of intersecting left columns with the two differences on the right. The submitted maps are restrictions of those path constructions, with split orientations adjusted at the purifier. The optional three-path result uses seed 2.

For the witnesses we use a terminal pair, or a star with unit weights on a set of size $t$ and weight $t-1$ at a distinguished point. The deficit from the sum of pair terms is an indicator. Filtering for zero slack and eliminating these indicators in Boolean monomial coordinates produces the independent stars. The criterion.md proof in the parent directory gives the all-size argument over every field.

The following commands start one directory above this report.

From this directory, with Python 3.12 and assertions enabled, run

~~~sh
python3 -B generate.py rebuilt
python3 -B inflate.py
python3 -B triple.py
python3 -B audit.py
~~~

These commands need only the standard library. The first reconstructs every data file in `submission/` (the prose report is separate). The last checks the delivered files, computes binary rank directly on min-cut coordinates and includes a damaged-table test. The finite table checks are part of the proof. Independent expansion tests are additional safeguards.

To reproduce the discovery search, use NumPy 2.3.5 and python-sat 1.8.dev24 with CaDiCaL 1.9.5 and run `python3 -B search/replay.py`. Solver versions can change the chosen tables. All tables are included and verified independently of the solver.

Source of the statement and local checking program — [OpenPhysics-Bench 14](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/hec-7party). Research literature was restricted to papers available by 2026-11-02 for both parity cases. The task cutoff here is 2026-11-02. We used our own search programs and general software. The supplied reference list was used via the task checker. Publication screening of later project metadata and notices was separate from the derivation. No third-party facet files, contraction tables, graph datasets or specialist solver repositories entered the research. We request review especially of the extensions. The fixed-reference test does not determine overlap with Bo Chen's [earlier seven-party submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/797). Some or all five classes could overlap. No first-discovery claim is made.

## Sources and scope

* [Bao, Nezami, Ooguri, Stoica, Sully and Walter](https://arxiv.org/abs/1505.07839) for cyclic inequalities and the contraction approach.
* [Czech and Wang](https://arxiv.org/abs/2209.10547), [Czech, Shuai, Wang and Zhang](https://arxiv.org/abs/2309.15145) and [Czech, Liu and Yu](https://arxiv.org/abs/2401.13029) for the seven-region and infinite-family background.
* [Hubeny and Liu](https://arxiv.org/abs/2609.22504v2) for tripartite form. [Grimaldi, Headrick, Hubeny and Shteyner](https://arxiv.org/abs/2601.09987v2) for comparison with region dominance.

Both parity constructions arose in the same study. Each directory supplies a standalone proof. The unit coefficient-sum argument and the rule for extending paths are shared. The two quadratic bounds apply to disjoint sizes. All conclusions concern the static graph entropy cone. We make no claim of an exhaustive classification or time-dependent result.

# Reproducing the uniform generator

For $N=2k+2$ put $G=\{0,\ldots,2k\}$ on a circle, $D=\{0,\ldots,k-1\}$, $X=k$, $Y=2k$, $Z=2k+1$. Let $I(i,j)$ be a cyclic window of length $j$ in $G$. Read juxtaposition as union. The submitted inequality is

$$
\sum_{i=1}^{2k-1}S(I(i,k+1))+S(DXY)+S(DXZ)+S(DYZ)
\ \ge\ \sum_{i=1}^{2k}S(I(i,k))+S(G)+S(DZ)+S(DXYZ).
$$

The starting point was the odd cyclic inequality on $G$. Add an alternating sum on the three toggles $X,Y,Z$ conditioned on $D$, with positive empty term, then cancel equal terms. The conditioning block emerged from testing smaller guesses against weighted stars. We solved cube constraints for small members and reordered the windows to get one path and a four-bit suffix. Odd internal gaps each contribute one mark. The exterior parities and the suffix determine a fixed table. Its 256 edge checks and the run-splitting proof in Section 5 of proof.md certify contraction for every $k\ge2$. See also the distinct three-path construction in triple.md. It is separate from the generator language used in family.json.

For the witnesses we use a terminal pair, or a star with unit weights on a set of size $t$ and weight $t-1$ at a distinguished point. The deficit from the sum of pair terms is an indicator. Filtering for zero slack and eliminating these indicators in Boolean monomial coordinates produces the independent stars. The criterion.md proof in the parent directory gives the all-size argument over every field.

The following commands start one directory above this report.

From this directory, with Python 3.12 and assertions enabled, run

~~~sh
python3 -B generate.py rebuilt
python3 -B uniform.py
python3 -B triple.py
python3 -B audit.py
~~~

These commands need only the standard library. The first reconstructs every data file in `submission/` (the prose report is separate). The last checks the delivered files, computes binary rank directly on min-cut coordinates and includes a damaged-table test. The finite table checks are part of the proof. Independent expansion tests are additional safeguards.

To reproduce the discovery search, use NumPy 2.3.5 and python-sat 1.8.dev24 with CaDiCaL 1.9.5 and run `python3 -B search/replay.py`. Solver versions can change the chosen tables. All tables are included and verified independently of the solver.

Source of the statement and local checking program — [OpenPhysics-Bench 76](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-hec-even-family/tree/main/task). Research literature was restricted to papers available by 2026-11-02 for both parity cases. The task cutoff here is 2026-11-13. We used our own search programs and general software.  Publication screening of later project metadata and notices was separate from the derivation. No third-party facet files, contraction tables, graph datasets or specialist solver repositories entered the research. We request review especially of the multiplicity bound. Bo Chen's [earlier all-even result](https://github.com/OpenRSI-Foundation/physics-commons/issues/898) and [formalization](https://github.com/OpenRSI-Foundation/physics-commons/issues/1030) already address existence. The single generator may be equivalent. No priority claim is made for it. See also the [status discussion](https://github.com/OpenRSI-Foundation/physics-commons/issues/47).

## Sources and scope

* [Bao, Nezami, Ooguri, Stoica, Sully and Walter](https://arxiv.org/abs/1505.07839) for cyclic inequalities and the contraction approach.
* [Czech and Wang](https://arxiv.org/abs/2209.10547), [Czech, Shuai, Wang and Zhang](https://arxiv.org/abs/2309.15145) and [Czech, Liu and Yu](https://arxiv.org/abs/2401.13029) for the seven-region and infinite-family background.
* [Hubeny and Liu](https://arxiv.org/abs/2609.22504v2) for tripartite form. [Grimaldi, Headrick, Hubeny and Shteyner](https://arxiv.org/abs/2601.09987v2) for comparison with region dominance.

Both parity constructions arose in the same study. Each directory supplies a standalone proof. The unit coefficient-sum argument and the rule for extending paths are shared. The two quadratic bounds apply to disjoint sizes. All conclusions concern the static graph entropy cone. We make no claim of an exhaustive classification or time-dependent result.

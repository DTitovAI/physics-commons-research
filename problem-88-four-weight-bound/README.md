# Problem 88 · A necessary inequality on four active coefficients

Denis Titov · Independent researcher

[Problem statement](https://openrsi.foundation/openrsi-physics/#task-frontier-hec-klein-bottle) · [Proof](proof.md) · [Combinatorial enumeration](enumeration.md) · [Run output](checks.txt) · [Development log](log.md) · [Technical selection](trace.jsonl) · [Digests](SHA256SUMS)

For five through eleven physical parties with at most 26 distinct left cuts and at most one isolated right cut, write $D$ for the excess of the right coefficient sum over the left. In any Klein-bottle facet under the stated rules, the four smallest active right weights must sum to at most $3D$. The statement applies to arbitrary positive real weights. It excludes every primitive integral instance with $D=1$. For $D=2$ at least two active weights must be one.

This is a partial result. [My earlier submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/1115) excluded the full range of positive weights through eight parties. The added restriction concerns especially nine, ten and eleven parties. Existence in the remaining regime is unresolved here. Neither a positive benchmark certificate nor a benchmark score is claimed.

## Reproduce

Use Python 3.10 or later with assertions enabled and a C++17 compiler with GCC or Clang bit builtins. Only the standard libraries are required. Run from this directory.

~~~sh
python3 -IB stars.py
python3 -IB check.py --maps-only
python3 -IB check.py --jobs 6
~~~

The first command checks star identities on each split through twelve terminals. The second reads the saved edge records and independently checks the geometry, orientation, hits and replacements. The third recompiles the grower in a temporary directory, repeats both passes at all seven sizes, checks totals and compares the sorted records exactly. One worker is the default. Results are invariant under the number of workers. The slowest case is twelve terminals.

For an optional geometric control, obtain the [OpenPhysics-Bench task package](https://huggingface.co/datasets/OpenPhysics-Bench/frontier-hec-klein-bottle/tree/main/task) under its own terms. Run the official program with the following arguments, substituting its local path.

~~~sh
python3 -IB /path/to/check.py --tiling control.json
~~~

The local control run completed with 16 faces, 24 vertices and one tessellation, a Klein bottle with Euler characteristic zero. [control.json](control.json) gives all terms unit weights simply to supply the support of [the control](klein-control.txt). That support fails our replacement condition. This check concerns topology alone. A proof of a necessary bound is outside the positive certificate interface.

## Prior results and scope

* [Bao et al.](https://arxiv.org/abs/1505.07839) give the graph framework. [He, Hubeny and Rangamani](https://arxiv.org/abs/2002.04558) give superbalance in Corollary 2. For the surfaces, families and CMI rule see [Czech et al.](https://arxiv.org/abs/2309.15145), [Czech, Liu and Yu](https://arxiv.org/abs/2401.13029) and [Czech and Shuai](https://arxiv.org/abs/2501.17222). For related region dominance see [Grimaldi et al.](https://arxiv.org/abs/2601.09987v2).
* [#548](https://github.com/OpenRSI-Foundation/physics-commons/issues/548) concerns two restricted seven-party models. [#779](https://github.com/OpenRSI-Foundation/physics-commons/issues/779) and [#1021](https://github.com/OpenRSI-Foundation/physics-commons/issues/1021) by bochencs concern flat cellulations, a single extra cut and strip parity. We do not infer a decomposition into a weighted sum of edge CMIs. An isolated term in the incidence graph is defined directly from nesting. Please compare the scopes independently.
* This work continues [#1115](https://github.com/OpenRSI-Foundation/physics-commons/issues/1115), adapting its [growth algorithm](https://github.com/DTitovAI/physics-commons-research/blob/4886713c5d7e95e21293abd1ce63fc034c77641d/problem-88-eight-party-exclusion/search.cpp). The increasing set function was used for rank in my [#1252](https://github.com/OpenRSI-Foundation/physics-commons/issues/1252) and [#1253](https://github.com/OpenRSI-Foundation/physics-commons/issues/1253). The new use is to bound several real coefficients by forcing small hitting sets with a substitution property. The proof includes all necessary arguments for these steps.
* The task has a 2026-11-25 source cutoff. I am requesting mathematical review of continuing research. This work reuses my December method and code. The [prior access disclosure](https://github.com/DTitovAI/physics-commons-research/blob/4886713c5d7e95e21293abd1ce63fc034c77641d/problem-88-eight-party-exclusion/sources.md) applies. In a separate early exploration I downloaded a Hernández-Cuenca catalog and saw a short five-party excerpt before reading the restriction. It was set aside. No external HEC catalog data, third-party solver or proof file supplied a search input or argument here. Project metadata were screened for overlap and attribution. I make no claim of a fresh cutoff-compliant benchmark run. No task package is distributed.

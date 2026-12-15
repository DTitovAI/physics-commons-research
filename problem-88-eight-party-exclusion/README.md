# An eight-party exclusion for a Klein-bottle holographic facet

Denis Titov · Independent researcher · 15 December 2026

[OpenPhysics-Bench Problem 88](https://openrsi.foundation/openrsi-physics/#task-frontier-hec-klein-bottle) · Partial analytic and computational result

For the reduced full-incidence disk maps defined in [proof.md](proof.md) with at most 26 distinct left cuts, no holographic facet admits even one Klein-bottle tessellation at five through eight physical parties. A single exact obstruction for each support works for all positive real weights and every simultaneous choice of inactive right cuts.

The remaining nine-, ten- and eleven-party cases require at least ten distinct left membership words. The proof also gives a deletion-parity obstruction at arbitrary size. There is no positive facet certificate or global impossibility claim.

## Reproduce the computation

Run in this directory with Python 3.10 or later and a C++17 compiler supporting the usual GCC or Clang bit builtins.

~~~sh
python3 -IB check.py --jobs 5
python3 -IB replay.py
~~~

The first command defaults to one worker if the option is omitted. It compiles [search.cpp](search.cpp) with the compiler in CXX or c++, generates temporary support lists, relabels via [perm.py](perm.py), and checks [separators.json](separators.json) in both directions against the generated lists. Compare [checks.txt](checks.txt). No optimizer, external catalog, proprietary input or official program is needed. The first command can take several minutes. The second validates edits in the [technical record](actions.jsonl).

A row in the JSON array is an array of four fields. These are the terminal count, the list of left masks, the list of required right masks, and a list of pairs consisting of a star mask and a signed integer. For every additional possible right term the verifier generates the corresponding column itself. The optional [dual.py](dual.py) used NumPy, SciPy and HiGHS to discover these rows. To look for a row for an individual list, run the compiled search executable with arguments K, small flag, hex flag and output path, without sharding. Then run the following command on that text output.

~~~sh
python3 -B dual.py new-rows.json supports.txt
~~~

Different correct rows are possible. The mathematical checks in [check.py](check.py) use the standard library and exact integers.

[Source disclosures](sources.md) · [Development and comparisons](log.md)


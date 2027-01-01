# PC-91422 · one braking interval throughout the strict range

[Proof](proof.md) · [interval certificate](check.py) · [expected output](check.txt) · [secondary diagnostic](adverse.py) · [diagnostic output](adverse.txt) · [work log](log.md) · [technical record](trace.jsonl) · [checksums](SHA256SUMS).

Proposed full solution using the published problem and the fixed versions of the four linked notes in §1 of the proof. Earlier #16743 gives all periods only for sufficiently large acceleration. This argument excludes every remaining multiple-block minimizer. The interval verification is part of the proof.

Use Python 3.12 and python-flint 0.9.0. In an environment with that package installed run `python3 check.py` without arguments. The default precision is 128 bits. Both phases must finish normally. A subdivision failure, exception or partial output is inconclusive. The computed cover is regenerated, with no data files or network access. Floating-point root guesses are never accepted on their own. The last columns count leaves and outer depth. Small differences in subdivision across builds are immaterial if all checks pass.

Run `python3 adverse.py` for a separate floating-point diagnostic in physical units. It tests selected caps and deliberately weakens one factor. It neither proves the inequalities nor replaces the interval run. There is no official problem checker. Independent verification of the proof and its inputs remains desirable.

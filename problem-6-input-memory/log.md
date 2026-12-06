# Research and verification log

6 December 2026, Gulf Standard Time. AI-assisted work by Denis Titov using OpenAI Codex (GPT-6). This record covers the two claims in the [submission](README.md). Commands use relative paths or named variables for the external tables and authorized verifier.

## Scope and earlier work

The initial [nine-input submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/270) used corner states, stabilizer Choi graphs and a Bloch-polytope test. Its five-qubit control passed at A/L1. We retained that control and extended the exclusion in two directions. The small-graph generator, control and archived checker output here match commit `edd0decbb312298946f709d4fee82981f8a140d4`. The [prior proof](https://github.com/DTitovAI/physics-commons-research/blob/edd0decbb312298946f709d4fee82981f8a140d4/problem-6/proof.md) supplies the reduction up to changes in notation.

## Finite bound

- The initial calculation processed one output at a time. A second implementation shared a Walsh transform over all outputs of one graph. Rounding is followed by conservative error bounds and an exact calculation for any unresolved inequalities. The [finite proof](finite/README.md) details both screens.
- The original eleven-input computation ran from 17:27:43 to 18:08:27 GST in 13 consecutive batches. The [batch reports](finite/segments) contain 128 intervals, 1,274,068 graph representatives and 16,031,485,526,016 reduced assignments. There were no exits from the polytope and no boundary equalities at this size. The SHA-256 of `joint.cpp` recorded for that run was `8aaa2d691e5808b12bbb5abf9d5425cc7e1d046511bcb1e99712dbb9dd0c1118`.
- For both nine and ten inputs we ran both C++ implementations in full. At eleven the independent fixed-output scan covered the first 10,000 rows. We separately evaluated the reported near-boundary cases by direct Pauli multiplication. Each of the 19 reported eleven-input witnesses agrees with the fixed-output prefix. The program counts symmetry-reduced assignments, which can still include equivalent physical protocols.
- The replay in this package checks the stored reports against the digests of the published tables. The instructions distinguish the sample replay performed during packaging from the original exhaustive calculation. The three graph files are obtained separately from [Danielsen](https://www.codetables.de/larsed/vncorbits/). The [classification](https://arxiv.org/abs/math/0504522) is an external premise.

## Memory bound

- The first attempt used the convex hull of three independent one-qubit vertices up to a joint Clifford. Both outcomes of a four-body $ZZZZ$ measurement escaped it. Repeating the search gave five additional states in total. [Separating witnesses](memory/separators.json) verify why the smaller hull failed.
- Numerical linear programming with SciPy/HiGHS was used to search for sparse decompositions. Exact reconstruction produced the stored certificates. Grouping by sorted magnitudes alone was insufficient. Every grouping in the proof has a checked signed symplectic map. The final closure tests use integers in the quadratic ring and require no optimization software.
- The one-stream proof verifies all 630 exceptional steps and 756 reductions. We then tested the 21 unordered pairs of register types using their actual Clifford symmetries. The exhaustive merger computed 1,372,258,944 pairs across 680,684 frames. All face and polytope tests passed.
- Direct complex matrices checked 4,096 Pauli products, all 756 cases in each of two transition tests and 42,336 Bell-label pairs. We altered a numerator, a denominator and two maps in memory. All four altered cases were rejected. These are cross-checks of the formulas and certificate reader.
- Searches with a larger persistent register failed to yield a better verified threshold. They were selective and do not extend the three-qubit theorem. The memory argument covers a final joint operation on two independent streams, each receiving one fresh input per step.

## Packaging and review

The research literature cutoff was 31 October 2026. Sources used in the proof are listed in the [overview](README.md). For a later overlap check we viewed [Physics Commons #165](https://github.com/OpenRSI-Foundation/physics-commons/issues/165) and [Open Quantum Problems #73](https://github.com/jpbruneton/open_quantum_problems/issues/73). Those searches concern structured codes or particular proposed weight enumerators. A separate enumerator investigation overlaps that later work and is omitted here. No proof, numerical parameter, program or search target from those discussions entered the two submitted calculations. The comparison does not establish priority.

The package includes a [redacted activity record](trajectory.jsonl) reconstructed from the retained activity summaries, commands, program outputs and verification runs. It identifies the original calculation and the later replay separately. The check of `submission/protocol.json` only evaluates the conventional five-qubit protocol.

The following commands reproduce the packaging checks with the required inputs available. For a new exhaustive finite computation replace `sample` by `full`. See the [guide](README.md#reproduction).

```sh
python3 -I finite/reproduce.py "$TABLES" sample --jobs 6
PYTHON=python3 JOBS=4 sh memory/reproduce.sh
python3 -I "$CHECK" "$PWD/submission"
```

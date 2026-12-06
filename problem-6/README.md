# Nine-input obstruction to improving the face-state distillation threshold

Denis Titov (DTitovAI), 6 December 2026. AI-assisted partial result for [OpenPhysics-Bench Problem 6](https://openrsi.foundation/openrsi-physics/#task-p1-magic-distillation-v2).

The [computer-assisted proof](proof.md) certifies a 14-vertex Bloch polytope invariant under every postselected stabilizer reduction of at most **nine independent qubits to one**. It rules out any improvement of the five-qubit threshold $\sqrt{3/7}$ with those input counts, including all stabilizer signs, and extends to arbitrary-depth trees with one quantum wire per edge, even without twirling. A strict improvement by one code therefore needs at least ten inputs. The limit for larger irreducible blocks is open.

There is also an equality classification for connected pure Choi tensors with corner inputs. For two to nine inputs only the five- and nine-input cases meet the boundary. Every nine-input equality factors into two six-leg wheel graph tensors along a single wire.

The [official program output](check_output.txt) is valid, A, L1 for the **known five-qubit control** at $r_0=0.6547$. The checker tests a protocol. It cannot certify the exclusion theorem or the equality classification. Both are submitted for separate mathematical review. There is no claim of a new threshold or of scoring a higher milestone.

## Reproduction

Use C++17 with signed `__int128` support and Python with NumPy (tested with Python 3.12 and NumPy 2.3). Leave assertions enabled. Run from this directory.

```sh
D=$(mktemp -d)
c++ -std=c++17 -O3 allroots.cpp -o "$D/allroots"
"$D/allroots" 9 > "$D/main.txt" 2> "$D/main.log"
cmp allroots.log "$D/main.log"
cmp allroots.txt "$D/main.txt"
c++ -std=c++17 -O3 enum.cpp -o "$D/rooted"
"$D/rooted" 8 > "$D/rooted.txt"
cmp search.txt "$D/rooted.txt"
python3 -I crosscheck.py
python3 -I equality.py
```

The first run takes several minutes on one desktop CPU core. The exact fields `outside_poly` and `improve` must both vanish at every size. The calculations test [2,120,982,414 cases](allroots.txt) and [120,732,308 cases](search.txt) with different root conventions. They share the underlying stabilizer formula. Floating diagnostic maxima and the choice among tied illustrative arguments can vary by platform. In that event compare the integer fields and keep the supplied text files for the two Python cross-checks. The first Python program [counts the graph sets independently by Burnside and tests 17 contractions using dense arrays](independent.json). The second [counts all corner equalities on the two saturating graphs and verifies an explicit cut and isomorphisms](equality.json).

For the control, obtain the [official task package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/7faa3308f9ff0275edb20a3242dcadb7f5e668bb/tasks/p1-magic-distillation-v2) under the provider's terms. Set `CHECK` to the absolute path to its unmodified `tests/check.py` and run `python3 -I "$CHECK" "$PWD/submission"`. The checker SHA-256 is `78667b985896e5d331cac9178c6f6a975b08a179de2130993ead67383bb8b909`. Restricted third-party files are excluded.

## Research context

- [Bravyi and Kitaev](https://arxiv.org/abs/quant-ph/0403025) give the five-qubit protocol. [Campbell and Browne](https://arxiv.org/abs/0908.0838) analyze the structure of distillation protocols. [Van den Nest, Dehaene and De Moor](https://arxiv.org/abs/quant-ph/0308151) describe graph transformations under local Clifford gates. [Rall](https://arxiv.org/abs/1702.06990) treats signed weight enumerators.
- [Kalra and Prakash](https://arxiv.org/abs/2501.10163) study invariant theory for a structured code family. [Zurel, Jana and de Silva](https://arxiv.org/abs/2603.18560) study quadratic-residue codes. [Sethi](https://arxiv.org/abs/2610.37807) gives a quantitative non-distillability region. Here the central test is closure of a particular polytope up to nine inputs, without code-linearity assumptions beyond the stabilizer formalism. I found no identical result in the sources checked. The task's literature cutoff of 31 October 2026 was used. The calculation was built independently from the graph-state representation.

[Log](log.md) · [Progress](progress.md) · [Summary](report.md) · [Redacted activity record](trajectory.jsonl). Text and results CC BY 4.0, original code Apache-2.0.

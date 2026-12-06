# Lower bounds of 1616 and 7104 for the square Hubbard encoding cost

[Problem 5](https://openrsi.foundation/openrsi-physics/#task-hubbard-encoding-cost) · Denis Titov (DTitovAI), independent researcher · AI-assisted mathematical submission

**Theorem.** For open squares of side $L\ge6$, the total Pauli weight of every faithful encoding on $2L^2$ qubits is at least $30L^2-34L-32$. Spin mixing is allowed. The exact minimum is open.

[New proof](complete_planes.md) · [Exact finite checks](plane_checks.json) · [Research log](log.md) · [Redacted verification run](trajectory.jsonl)

## What changes

The [public project summary](https://openrsi.foundation/openrsi-physics/#commons/grand-challenges/Problem-5) listed 1516 and 6636 when this follow-up was prepared. The [4 December revision of issue 194](https://github.com/OpenRSI-Foundation/physics-commons/issues/194#issuecomment-7415817498) already gave 1588 and 7028. This follow-up uses the latter as the comparison, gaining another **28** at side 8 and **76** at side 16. Only the extra step is claimed here.

The new argument separates individual low-cost axes from complete triples of axes on a qubit. At the two relevant thresholds, certain pairs of low-cost axes force a third axis of cost ten. The resulting restriction on complete planes saves $6L-20$ in the lower bound. The proof includes the exception count for singleton lifts and does not assume that output qubits separate the two spins.

## Reproduce

Use Python 3.10 or later with assertions enabled. The new check uses only the standard library. The earlier flow check also needs NumPy and SciPy. The recorded environment used Python 3.12.14, NumPy 2.3.5 and SciPy 1.18.1.

~~~sh
python3 -B verify_planes.py > planes.replayed
diff -u plane_checks.json planes.replayed
python3 -B verify_bound.py > threshold.replayed
diff -u verification.json threshold.replayed
python3 -B verify_spin_cuts.py > cuts.replayed
diff -u spin_cut_checks.json cuts.replayed
~~~

The first command enumerates low-cost masks modulo both spin complements, checks which masks can occur outside the smaller spaces and tests anticommutation and third-axis costs for all relevant pairs and lifts. It covers sides 6, 7, 8, 9 and 16. Controls show failures when the singleton exclusions are removed or cost ten is admitted. The general theorem relies on the written argument.

The [first proof](proof.md) and [spin-cut proof](spin_cut_bound.md) supply the prior geometric and rank lemmas. Their source files, codes and two example encodings are copied unchanged from [the earlier materials](https://github.com/DTitovAI/physics-commons-research/tree/01565c2aaa9066d97f11ead741ca2b1bd4bc80ee/problem-5). [Original run record](https://github.com/DTitovAI/physics-commons-research/blob/5fec473130f7cf1d0b9f83a009701e8c80b34984/problem-5/trajectory.md).

With authorized access to the [official task package](https://huggingface.co/datasets/OpenPhysics-Bench/openphysics-bench/tree/main/tasks/hubbard-encoding-cost), run the following command from this folder.

~~~sh
python3 -I /path/to/tests/check.py submission
~~~

[Official checker output](check_output.txt) refers solely to the existing upper-bound witnesses of cost 2118 and 10176. These examples are included for reproducibility. There is no new claim about those witnesses, their score or milestone. The checker does not certify universal lower bounds.

## Related work

[Soga, issue 135](https://github.com/OpenRSI-Foundation/physics-commons/issues/135) counts weight-one terms. [Ivory's clarification in issue 43](https://github.com/OpenRSI-Foundation/physics-commons/issues/43#issuecomment-7407628621) restricts the stronger tree bounds to spin-separated ternary trees. [Hernandez, issue 41](https://github.com/OpenRSI-Foundation/physics-commons/issues/41) and [Yang et al.](https://arxiv.org/abs/2604.17630v2) provide constructive context. These comparisons do not certify priority beyond the works checked.

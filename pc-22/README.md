# Intrinsic hoop width and the optimal parallel-plane sweep for cubic shell cuts

The unrestricted uniform Birkhoff width divided by the shell normalization lies strictly between **0.99828587917 and 0.99828587923**. The maximum is attained only at amplitude 1/8. A closed geodesic tilted to the axis gives the optimum there. The supplement proves the relation to sweeps by level sets, the exact one-dimensional reduction and the small-amplitude expansion through sixth order. [Intrinsic-width proof](geodesic-width.md) · [Rational and interval certificate](certify_geodesic.py)

For the constant-width family with support $1+az^3$, $1/8\le a\le1/4$, a single sweep direction bounds the Birkhoff circumference divided by $4\pi M_{\rm shell}$ by **0.9987014253**. The best uniform plane direction can improve this value by at most $5\times10^{-10}$. A short direct proof gives the coefficient $98177/98304$ without numerical integration. The optimal plane width near the sphere is $1-a^2/12+77a^4/5184+O(a^6)$. [Proof](proof.md) · [Certified interval](plane_enclosure.json)

The registered checker verifies the weaker estimate available in its specified quadratic certificate format. The upward-rounded objective is **0.9989990951624433**, compared with the frozen coefficient 1. The submitted rational certificate is within $10^{-14}$ of the best continuous value in that format. The parent problem of a general horizon criterion for nonspherical collapse remains open. [Certificate](submission/certificate.json) · [Official local verdict](check_output.txt)

## Reproduction

Run in this directory with Python 3.12, SymPy, NumPy, SciPy and python-flint 0.9.0.

~~~sh
python certificate.py
python -I /path/to/original/tests/verifier/check.py submission
python certify_slices.py --save plane_enclosure.json
python certify_geodesic.py
python expand_geodesic.py
python independent_geodesic.py
~~~

The angular grid and orientation cover use Arb for the rigorous comparisons. Floating-point multipliers suggest trial values. Use the original checker and adjacent records file from the cited dataset revision. [Verifier](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000022/tests/verifier) · [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, calculations, literature search and writing.

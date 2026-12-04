# Exact translation orders and oblique periods of compactified cubic code A

For the z-compactification of Haah cubic code A, the certificate gives the exact order of unit x-translation for every circumference from 1 through 128. The frozen literature table ends at 22. This reaches the whole range accepted by the current PC-472 checker. The first additional entry, at 23, is 8388606. The official local verdict is A/L3, score 128. [Certificate](submission/orders.json) · [Official output](check_output.txt)

For every circumference the proof describes exactly which joint translations fix every charge. It determines the two oblique orders and gives closed formulas when the odd part of the circumference is one above or below a power of two. In particular, Eq. (31) of Dua et al. is an equality throughout the odd-exponent family starting at exponent 3. The mixed periods distinguish circumferences 7 and 9, whose identical axial period is 126. [Proof](proof.md) · [Numerical table](mixed_orders.json) · [Dua et al., Table I and Proposition 1](https://arxiv.org/abs/1903.12246)

## Reproduction

With Python 3.12 and SymPy 1.14.0, run from this directory:

~~~sh
python orders.py .
python crosscheck.py
python -I /path/to/original/tests/verifier/check.py submission
~~~

Use the original verifier with its original records.json. The registered dataset revision is c8eaa2a1b604f4106a012d66f660644cbb6a8568. Each row of mixed_orders.json is [circumference, largest power of two dividing it, odd diagonal order, odd antidiagonal order, full axial order]. The two oblique orders in the full ring are obtained by multiplying the odd ones by the indicated power of two. The second script builds binary translation matrices on the full charge algebra and certifies minimality along all three directions. [Verifier package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000472/tests/verifier)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature search, code and writing. The contribution concerns this compactification and the fixed microscopic translation convention within the broader classification problem. [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

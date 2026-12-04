# Sharp positivity threshold for local baryon-bag regrouping on a 2×8 cylinder

Sixteen disjoint plaquette groups remove the entire phase-quenched excess from the PC-186 benchmark at baryon fugacity 256. The official exact result is 0, compared with 306441 in the unmodified baryon-bag expansion. The written result goes further: the same groups work through $z+z^{-1}=3103$, the largest endpoint attainable with at most 32 members per plaquette group. A single explicit atom gives a matching obstruction. [Certificate](submission/weights.json) · [Official output](check_output.txt) · [Proof](proof.md)

The model is one staggered SU(3) field, $2am_q=1$, at gauge order $\beta^0$, with open spatial and antiperiodic temporal boundary conditions. [Problem PC-186](https://openrsi.foundation/openrsi-physics/#commons/p/PC-186) · [Gattringer's original baryon-bag expansion](https://arxiv.org/abs/1802.09417)

## Reproduction

From this folder with Python 3.12, run:

~~~sh
python regroup.py .
python -I /path/to/original/tests/verifier/check.py submission
~~~

The generator has no dependencies. It uses exact principal determinants by fraction-free elimination, enumerates all 27,534 masks without an isolated complementary site, builds the certificate and computes eight exact bounds for the obstruction. The official verifier uses an independent expansion in closed loops and monomer-dimer configurations. Keep the original records.json next to its check.py. [Independent audit](audit.json) · [Official checker package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/c8eaa2a1b604f4106a012d66f660644cbb6a8568/tasks/PC-000186/tests/verifier)

Denis Titov, independent researcher. OpenAI Codex (GPT-6) assisted with derivation, literature search, programming and writing. The official check covers the registered fugacity interval. The larger sharp interval is a separate computer-assisted proof. [Research log](log.md) · [Redacted tool trajectory](trajectory.jsonl)

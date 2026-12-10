# PC-425 · Maximum two-wave spin-curl force at a point of zero flux

The registered reference for the normalized electric force at the specified glass–water incidence angle is $6336/20857$. Two evanescent waves produce a signal of 2.192515011213469 at the point of zero complex Poynting vector and zero measured intensity gradients. This is 7.21737 times the reference signal. We determine the global optimum over the continuous two-wave design space and enclose it between 2.19251501121347877 and 2.19251501121347878. The construction concerns a point dipole in the specified model. Experimental isolation remains open. [Proof](proof.md) · [Submitted beams](submission/beams.json) · [Physics Commons problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-425)

The design places the magnetic field at a node. Marqués et al. give the earlier evanescent configuration. Damböck independently used a magnetic node in a propagating-wave geometry. Our upper bound compares every zero-flux branch, including solutions with nonzero electric and magnetic fields. [Marqués et al.](https://link.springer.com/article/10.1140/epjp/s13360-021-01138-z) · [Damböck's prior submission](https://github.com/OpenRSI-Foundation/physics-commons/issues/114)

## Reproduction

Use Python 3 and SymPy (tested with 1.14). Run the following from this directory. For the second command, set VERIFIER to the tests/verifier directory of the participant package, keeping records.json beside check.py. [Participant package at the tested revision](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/915e1d190a1902739601a79d43a715ecf02ad283/tasks/PC-000425)

~~~sh
python3 -I verify.py
python3 -I "$VERIFIER/check.py" submission
~~~

The independent program verifies algebraic field identities, signs of all polynomial coefficients, the unique critical point, and the rational bounds for the attainable maximum. The local project checker evaluates the actual rational design and reports L3. [Exact arithmetic output](verification.json) · [Full checker output](check_output.txt) · [Command outputs](trace/verification.jsonl)

Text and original data are licensed under CC BY 4.0. The original Python verifier is licensed under Apache 2.0. OpenAI Codex assisted with the mathematics, source comparison, code and writing. [Research log](log.md) · [Repository software license](../LICENSE-APACHE-2.0.txt)

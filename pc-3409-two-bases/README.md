# Universal causal-order certification with trusted quantum inputs

Proposed full answer to [PC-3409](https://openrsi.foundation/openrsi-physics/commons/p/PC-003409/). Two label bases in the instrument make every ordered positive decomposition of the measured distributed POVM lift to one of the process. This holds for the bipartite and the two-plus-final scenarios with trusted inputs, including at the final station. It would refute the proposed strict inclusion. The switch test uses trusted dimensions 8, 8 and 2. The white-noise **ratio** threshold lies strictly between 1.576026698737 and 1.576026698743.

[proof.md](proof.md) contains the universal proof, a stability estimate, the certificate specifications and sources. [review.md](review.md) describes assumptions and checks. Run `python3 -I -B check.py` in standard Python 3.10+ with assertions on. The certificate matrices are inside the script. [checks.txt](checks.txt) gives expected output. No optimization software is needed to verify the integer certificate.

[log.md](log.md) describes the development. [trace.jsonl](trace.jsonl) contains selected UTC technical records. Personal data and local identifiers are excluded, and not every action, computation or script is included. [SHA256SUMS](SHA256SUMS) covers the seven other files. Independent expert verification is requested.

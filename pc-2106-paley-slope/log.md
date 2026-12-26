# PC-2106 · Technical work log

1. Started from the enumerator formula and tested the ternary cyclic argument for lengths 11 modulo 12. Found that Prakash and Zurel already treat this family. Changed the target to lengths 5 modulo 12.
2. Differentiated the enumerator formula using the Table 5 weight counts. Explored a parity count for the second spin sum. A naive reduction modulo four left uncontrolled orbits. That route is unused.
3. Derived the graph realization, fixed the normalization by the input parity trace and used inversion and Fourier symmetry for the marked pair. The slope becomes a nonsquare times a rational square.
4. Restricted the nonzero-site sum to four cosets for an odd prime-power subgroup. Checked the lost zero-coordinate term before squaring the matrix. Compared the direct spin sums with the table at lengths 5 and 17, and checked all sixteen fixed configurations at 29 and 53.

The [technical selection](trace.jsonl) includes selected search queries from the session export, local source retrieval records, working notes, proof and test snapshots, check commands and outputs in UTC. Some queries, commands, attempts, edits and intermediate outputs are omitted. Working notes can contain tentative or abandoned arguments. The claim and its justification are in [proof.md](proof.md).

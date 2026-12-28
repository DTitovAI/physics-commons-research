# PC-91230 · a sharp bound in the taper plane

[Proof](proof.md) · [Internal review](log.md) · [Checks](check_output.txt) · [Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91230)

Partial result. The sharp candidate holds for affine heights above convex footprints with a transverse spanning chord, in the plane specified in §1, and under simultaneous affine transport of body and plane. The general conjecture remains open here.

Use Python 3.9 or later, assertions enabled. Both scripts use only the standard library.

    python3 -I -B check.py
    python3 -I -B crosscheck.py

The first command is the exact certificate for §§4–5. The second computes rational projected hulls and moments for explicit bodies, then reconstructs the two rational sign tables using 45 grid values per multiset and exact interpolation in both variables. The latter check avoids packed arithmetic. The optimizer and double-zero tests are in the first script. Neither command is an official verifier.

The selected UTC events in trace.jsonl include source metadata, various technical notes, the first failed identity test and its correction, proofs, code and outputs. A personal path in the failed output is redacted. Some searches, commands, attempts, edits and intermediate output are omitted. SHA256SUMS covers the other files.

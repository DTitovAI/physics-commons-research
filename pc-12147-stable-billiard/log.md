# PC-12147 · Technical work log

1. Compared the isotropic tangent and infinity charts in Weinreich's construction with the surface stability criterion. Reduced the question to the forward images of all residual tangency points.
2. Encoded all choices by monic divided polynomials over one marked incidence, rather than choosing a generic branch. The determinant detects a critical endpoint even when roots collide.
3. Tested a Laurent-series specialization first on a cubic, then for arbitrary degree. The specialization need only lie in the incidence. Tested incoming roots separately and checked the extra look-ahead step for indeterminacy.
4. Recovered the outgoing valuation by the Newton polygon on the original line. Checked a split tree and critical controls by a finite-field calculation. The argument for the other axis uses a separate witness obtained by swapping variables.

The [technical selection](trace.jsonl) includes selected search queries from the session export, local source retrieval records, working notes, proof and test snapshots, check commands and outputs in UTC. Some queries, commands, attempts, edits and intermediate outputs are omitted. Working notes can contain tentative or abandoned arguments. The claim and its justification are in [proof.md](proof.md).

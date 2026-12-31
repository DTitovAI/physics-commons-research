# PC-8513 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Both centers at maximum degree four for pieces of vertex-cover number at most five, their necklaces and graphs built by inserting chains of pieces on every edge of an arbitrary simple subquartic host.

No earlier PC-8513 solution was located in the catalogue or issue search. My PC-8516 result [#6955](https://github.com/OpenRSI-Foundation/physics-commons/issues/6955) uses fixed-color terminal counts for parallel paths. Here I control series products of responses of general marked pieces and then the connected-component expansion on the host.

## Development

Closing a chain through missing edges keeps degrees below the ceiling. Initial numerical tests did not give a counterexample. I separated one large response from all others, reduced each exterior estimate to a rational polynomial sign test, and used an exact disk recursion for short exceptional rings. The first normalization test exposed different removed linear factors. The corrected identity compares the full polynomials. Small effective edge weights then allow a vertex deletion bound uniform in host size.

## Verification and scope

Exact integer tests include 50,929 representatives with designated covers, 19,701 distinct unmarked polynomials and 337,560 distinct response pairs. The proof extends the bounds to arbitrary lengths and host orders.

Both unrestricted conjectures remain open, including at degree four. The length restrictions apply to host edges only. The proof gives the incidence rules and closure under one-vertex and bridge joins.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3, pypdf, NumPy during exploration and Git. Sources compared using the public catalogue and submission titles and texts.

Partial redacted selection from the Codex session export and the contemporaneous research log. Includes dated technical tool excerpts, source records, research notes, program inputs and outputs, and the proof. Local identifiers and private details removed. Exploratory estimates and failed checks are superseded by the proof and final successful run. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

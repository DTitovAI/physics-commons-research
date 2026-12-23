# PC-9973 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T13:34:05Z · target. Use radial PPT segments. Seek an inner approximation of the separable body and a certified outer enclosure that can be evaluated without a witness. Include endpoints on singular faces. Compare #2933.
- 2026-12-23T13:38:39Z · geometry. Finite primal codebook: use an epsilon-net of N^2-term mixtures and the inball I/N with radius N^-2. On a ray u, the score s-N^2 w of a net point with longitudinal coordinate s and transverse norm w is below the separable radius, within (1+N^2) epsilon at the maximizing end. Countably many levels suffice, but fixed-size domains need a second construction. Try finite polynomial collision data for open patches using the gradient quotient from #2933 on many unnormalized product summands, never a block-positive operator.
- 2026-12-23T13:39:24Z · incidence. Use a whole (N^2-2)-simplex as a transverse aperture. Vertex data fixed before choosing weights and distance. Balance product factors by equal squared norms, simplex coefficients are fourth powers. A collision between the two quartic maps is now a real projective zero; exclude it by a fixed-size remainder identity for a perturbed octic, following the gradient trick credited to #2933. Radially expand through the aperture to either determinant boundary, including both ranks. Independently, a primal finite grid can enumerate safe apertures.
- 2026-12-23T13:42:01Z · proof. First complete proof. The numerical threshold in the short example is a test target to verify separately.
- 2026-12-23T13:42:28Z · diagnostics. Exact Tiles test, radial endpoints and univariate gradient-remainder controls.
- 2026-12-23T13:45:06Z · diagnostics. Built a rational frame of 80 vectors, including imaginary directions, and checked independence by exact elimination. Orthogonality is optional, transversality suffices.
- 2026-12-23T13:51:25Z · review. Rechecked the nilpotent power, spurious zeros, full-rank and singular endpoints, rational frame perturbation and distinction from the witness construction.
- 2026-12-23T13:52:09Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, bipartite PPT-entangled constructions, transverse simplices and separable polytopes. The witness-based all-rank construction and low-rank results are discussed separately. The [source notes](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

Test vanishing factors, a mixed collision, multiple critical roots, simultaneous singularity of both endpoint matrices, and stability of the rational frames.

Final reproduction in this folder used Python 3.9.6 standard library.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Exact rational checks include an 80-vector frame, the Tiles central ray with ranks nine and four, and a reduced octic remainder control. The uniform quotient is justified algebraically, without assembling the enormous qutrit version.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Pairing uses timestamps. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators are records of discovery, not additional references. The files contain intermediate stages, not a complete export. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.

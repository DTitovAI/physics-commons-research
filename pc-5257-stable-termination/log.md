# PC-5257 · Technical log

## Work record in UTC, started 23 December 2026

- 2026-12-23T16:20:54Z · target. Test whether a gapped opposite-sign band blocks a stable boundary. Require a converse construction and a check after profile relaxation.
- 2026-12-23T16:22:12Z · lift. Group bands by the other sign rather than by target gaps. Trivialize only complete clusters, preserve flow inside them, and test an unchanged source at a cut.
- 2026-12-23T16:22:36Z · local. Target one neutral approximate wave and its conjugate with a vanishing finite-site perturbation. Include zero frequency and edge disorder.
- 2026-12-23T16:24:43Z · model. Choose explicit fixed-drive relaxed and forbidden terminations, test the carrier by a Schur complement and phase winding.
- 2026-12-23T16:27:41Z · diagnostics. Link-Chern, relaxed edge and resonant matrix checks in NumPy. The two-cut calculation is a test, not the existence argument.
- 2026-12-23T16:29:34Z · proof. Prove the contact exclusion and the stable lift, then treat a source held fixed on cutting the nonlinear array.
- 2026-12-23T16:33:59Z · review. Probe the support quantifier, frame obstruction, comparison to earlier Kerr work and the distinction between signal and nonlinear stability.
- 2026-12-23T16:35:44Z · reproduction. Ran the packaged check script in isolation. Output matched the saved text byte for byte.
- 2026-12-23T16:37:30Z · citation. Checked the section headings in arXiv:2104.07449. The two-invariant edge discussion is in V B. This corrects the locator in earlier snapshots.

## Sources and comparison

The founding problem and open and closed intake texts were compared at the initial and follow-up snapshots. Search terms included the problem number, Krein separation, nonlinear Kerr bulk-edge theory, bosonic pairing, Chern frames and edge destabilization. The matching submission was #3069. The other Kerr and Floquet tasks have distinct observables. The [review and comparisons](review.md) describe the scope of this comparison. A prior result may have escaped the search.

## Falsification and reproduction

A trivial spectator obstructs the wrong termination criterion. A second spectator placement tests the opposite claim that any indefinite Hessian fails. We checked the zero-frequency construction, the determinant correction, and the stationary first variation after cutting.

Final reproduction in this folder used Python 3.12.14 and NumPy 2.3.5.

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

The script tests two Chern meshes, two relaxed finite ribbons and three resonant perturbations. The half-plane conclusions use the proof.

[Selected technical records](trace.jsonl) include UTC retrieval records, dated development snapshots, test code, results and the final command with its output. Private information is excluded. The record consists of selected technical entries and snapshots written as work progressed. The [separate session excerpt](session.jsonl) preserves original UTC call and return times from selected Codex technical events. Each included result is paired with its originating event. Identifiers, locations and private information were removed. Some inputs and outputs are excerpts, and third-party extracts are omitted. Search locators document discovery. The references are in the review. The files contain intermediate stages. This selection omits some searches, tool calls, output, and intermediate edits. It does not reproduce a full session. Intermediate artifacts document development. The final proof and check script in this directory supersede drafts.

OpenAI Codex assisted with analysis, proof writing, tests and internal review.

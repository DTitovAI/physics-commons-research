# Work log for PC-1389

Technical selection, 27 December 2026, UTC. Times refer to recorded events to the minute. The [event file](trace.jsonl) includes selected retrieval metadata, notes, intermediate snapshots, programs and test outputs. Early drafts and preliminary numbers there are superseded by the accompanying proof and checks. Some searches, commands, edits and unsuccessful attempts are omitted. Personal data and local environment identifiers have been removed from the selection.

- 11:50–11:51. Read the Commons statement, Qingyun Qian's #6589 and the linked proof at revision e392ba1892808afc52181dd31f1200a785295524. The scalar trace objective and a convergent outer enclosure were available. The question left for this work was to find an attaining protocol of bounded complexity at exact fidelity. Compared the thermodynamic sources in the problem and switching results on the matrix group.
- 11:52. Tested the switch-time Hessian against direct four-arc products with signed shifts. A linearized boundary test alone retained long alternating sequences. The normal second derivative on a null direction had the opposite sign to a local amplitude reduction.
- 11:53. Exploratory scan at time and bound one, thermal occupation 1/4, total transition rate four and unit phase coefficient. At fidelity 0.35, the grid suggested a negative first pulse of duration about 0.01 and a dimensionless cost near 0.30813523. Such a scan cannot certify the minimum.
- 11:54–11:55. Replaced the grid by integer interval elimination of all six patterns, including edges. At depth 24, 140 of 12,200 boxes remained. Increased depth to 34. Bracketed an actual level crossing for the upper bound. Used exact rational derivatives in an independent product expansion, then checked direct density-matrix evolution including the integrated heat.
- 11:55. Rechecked the catalog, submission texts and linked prior proof. The only matching submission found was #6589. No general priority claim for three-arc controls is made.
- 11:56–11:57. Wrote the second-column coherence identity, the fixed-fidelity boundary reduction and the switching argument. Checked zero diagonals, the flat thermal bias case, double zeros and central full returns. Made the second-order argument an explicit endpoint openness proof at fixed time.
- 11:58–11:59. Added the scalar-root prescription including identically zero equations and exceptional fibers. Enclosed the derivative of the two extremum equations on a box containing all candidate times. Tested the rate-only interpretation by adding a pure dephasing term.
- 12:01–12:02. Updated the comparison across open and closed submissions. Read the planar boundary comparison in Bae and Choi and checked the reference to Sachkov. Extended the injectivity test to the entire displayed rectangle. The determinant enclosure still excludes zero.

Reproduction commands from the directory containing the proof follow.

~~~sh
python3 -I -B check.py
python3 -I -B crosscheck.py
~~~

Final run in [checks.txt](checks.txt). The dimensionless optimum lies in [0.30813521691, 0.30813521699]. The certificate is for one instance. The general argument and the distinction from prior work are in [proof.md](proof.md).

OpenAI Codex assisted with finding the argument, drafting and testing. All verification reported here is internal.

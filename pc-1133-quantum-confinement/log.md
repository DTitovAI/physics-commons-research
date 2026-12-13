# Technical work log

13 December 2026, UTC. The file events, source comparisons and run outputs in [trace.jsonl](trace.jsonl) supplement this summary.

1. Compared the catalogue statement with Soffer §14.2 and AIM 445. Public access to the formal package returned HTTP 401. The public mathematical question and the checker scope were available. Used the uniform decay hypothesis throughout.
2. A signed perturbation of a compactly supported threshold potential works in dimension at least five. The harmonic tail fails to be square integrable below five. Developed an alternative positive-energy construction by phase feedback. The periodic primitive removes the oscillation, leaving drift minus one quarter times the envelope integral.
3. Cut off the potential in space. A direct attempt to integrate the uniform potential difference loses the small tail of the selected wave. Used the residual on that wave and the backward unitary limit instead. A prescribed slowly growing multiplier of logarithmic radius suffices. Checked why a pure logarithmic radius fails this particular absolute residual test.
4. Added a radial periodic density change with zero mass flux through the collar. Checked positivity in the core and absence of any positive radial or higher-channel eigenvalue after truncation. Compared with the fixed-ball escape result in issue 26.
5. Ran python3 -IB checks.py, with 5656 phase cases, 372 flux cases and 2838 cutoff cases. Ran python3 -IB diagnostics.py, with a maximum discrepancy below 0.0000002 on the finite radial interval and a drift ratio of -0.25627 at radius 2048 for the diagnostic envelope. Ran lake env lean Pulse.lean. Six auxiliary identities or estimates passed. Repeated the Python runs from a clean directory and repeated the Lean check. Results agreed.
6. Requested scope is a written mathematical review. There is no complete Lean encoding or official verdict.

# Development record

15 December 2026, UTC. This calculation shares a research period with Problem 82.

1. Read the public problem, earlier bipartite, wheel and four-terminal results, and Chen's pinned proof. Compared an independent exterior against pieces carrying a three-terminal partition state on each side. The sign of the three-terminal excess was left unrestricted.
2. Factored the terminal-pair terms out on both sides and again after joining at one interior vertex. The five-state input on each side gives a cross mass, two endpoint probabilities and two same-side corrections. The two-pair term left after the second translation has the opposite sign to the full join.
3. Multiplied the reduced pieces at ranks one through three. Distinct-index disagreement terms become squared distances after adding one private coordinate per piece. Centering then collapses the triple sum to a variance product minus a squared cross covariance.
4. Tested against direct enumeration of actual edge subsets. Checked the scalar inequalities in Lean after changing an unavailable import. Checked the product formulas again on a formal affine basis. Added the graph criterion using a separating vertex and the two-set version of Menger's theorem.
5. Compared the later formalization #1016 and checked the updated Schubr record. The changed comment in #782 concerned contributor attribution. The mathematical comparison is unchanged.

[Selected technical actions](actions.jsonl) include source lookups and digests, mathematical calculation records, file edits, test commands with outputs, the Lean result and scope checks. The recorded times are UTC action or record times. Some entries summarize a calculation or comparison when recorded. This is a normalized selection. Public task descriptions come from the OpenRSI-Physics catalog. [Replay](replay.py) checks the recorded edit hashes and final versions. No search for a positive witness was used as a substitute for the proof.

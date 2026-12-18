# Development notes

* Inspected the public task, the paper, related work and the authors' computational appendix. Compared the applicability rules for the GHZ and W tests.
* Tried cyclic comparison tables and scanned the changes allowed by a new atom on one source. Derivative estimates and trial formulae were exploratory. Asymmetric trials do not certify violations.
* Added a fourth value on two edges, interchanging two letters of the third to preserve A/B symmetry. Chose the two remaining local probabilities to match single and pair moments. Tested rational weights, reducing to a common denominator of 48 for the two longer source laws.
* Replaced the numerical search over the fifth branch with an envelope valid for every compatible member of the larger family. Matched a cubic to a square times a positive linear polynomial plus a positive remainder. The first exploratory certificate script lacked an import. The standalone exact verification uses no external formula files.
* Rechecked the counterexample after independent local noise. Added separate pair and triple corrections to conditional means. Combined the contraction with finite tables, a rounded-grid enclosure and polynomial sign tests, distinguishing relative and ambient boundary.
* Checked the main elimination algebra in Lean and used rational arithmetic for the test values. The first Lean attempt used an unavailable tactic. The final version uses congruence and polynomial arithmetic instead.

The selected UTC technical record includes trial scripts, source identifiers, file versions and recorded checks. Some exploratory actions and earlier searches are summarized. Exploratory scripts refer to the public computational appendix of da Silva, Pozas-Kerstjens and Parisio at revision 811bc6b57dc614994f42ef72cddd7b4d79972abd. The final verification is self-contained.

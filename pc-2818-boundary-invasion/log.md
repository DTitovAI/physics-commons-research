# Technical work log

13 December 2026 UTC · [Technical selection](trace.jsonl)

1. Checked the public card, issue index and [the three-mode source](https://arxiv.org/pdf/2505.16018). Anonymous access to the formal package returned HTTP 401. The work addresses the public statement analytically.
2. Removed the common doubled phase rotation. Derived the log-action and doubled-angle field. Inverting the predecessor map gave a way of reconstructing all left neighbors one after another. To handle possible zeros, added a finite-jet perturbation off the two endpoint collars and checked the full-rank determinant.
3. The total-action drift alone gave no control of the far interior. Split off the lower boundary problem. Retained the missing phase and expressed the transverse rate as conditional relative entropy. Used truncated differences to avoid assuming finite entropy. A comparison of controlled paths with equal block endpoints excludes equality by a circle pulse.
4. Treated invariant boundary patterns by selecting the first index of positive missing mass. This reduces existence to the upper-tail condition. Neither the terminal bath estimate nor positive transition densities establish that condition.
5. Ran the commands in [README.md](README.md). Exact jet recovery passed on 26 chains with lengths 4 through 16, plus 29 predecessor tests. Four numerical pulse checks used 8192 angles each. The initial Lean import was unavailable locally. Switching to an installed module allowed five auxiliary identities to compile. Repeated both programs and the compilation with matching results.

# PC-90012 work log · 7 December 2026

- Read public proposal #301 and the Founding card. Checked the identifier and distinctive phrases in repository issues and comments. Searched for weak-pump homodyne feedback, generated photon yield and pathwise pump budgets. Reviewed the two related abstracts linked in the README. No matching coefficient was located in this screening.
- Used the proposed Gaussian closure, with vacuum variance rescaled to one. Rewrote the photon number and pair moment balances so the only cubic-order term is a centered stochastic convolution paired with the deviation of the pump shape from the leading eigenfunction.
- Used the spectral gap and a causal quadratic completion with a random multiplier. A direct normalization by the full future norm of a random perturbation would violate predictability. Instead the lower bound uses bounded past decisions on future tangent shapes, with a deterministic terminal interval reserved for exact normalization.
- Compared a derivative formula for the coefficient with a fresh discretized eigensolve. The first implementation placed future intervals half a grid cell too early. For T = 1 the 384-cell relative deviation was about 1.54 percent. Aligning the split with cell boundaries reduces it to about 0.0053 percent. Checked mesh refinement for T = 1 and 2. A separate two-branch experiment tests finite-budget convergence against the nonlinear equations.
- The analytical result concerns the difference between two suprema in the stated weak-pump regime. The finite experiment checks a suboptimal example only. Commands and outputs are in trace/replay.jsonl.

Denis Titov (DTitovAI), independent researcher. OpenAI Codex (GPT-6) assisted with research, proof development, code and writing.

# PC-3402 · Uniform filtering with simultaneous local and shared observations

Denis Titov (DTitovAI) · Independent researcher · 13 December 2026 · Assisted by OpenAI Codex

[Model, theorem and policy costs](proof.md) · [Entropy and variance proof](estimates.md) · [Two-site obstruction](obstruction.md) · [Research log](log.md)

## Scope and result

[The problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3402) asks for hypotheses on a specified feedback family and collective scaling. This is a proposed answer for a class of qubit ensembles with a noncommuting mean-field coupling, adaptive local records, strong unobserved local replacement, an informative shared measurement $s_M S_Z$ and an optional observed rotation. The initialized single-site reference is faithful. The controllers use local records, their estimated empirical mean and the observed rotation. The feedback and reset assumptions in (1) are essential to the proof. 

For permutation-invariant input with two-site convergence, $s_M\to0$ suffices uniformly at every deterministic time and across the class. For product input the expected fixed-block trace-norm error is $O_k(M^{-1/2}+s_M)$. A fixed example shows that no such general factorization guarantee holds if bounded $s_M$ fails to vanish. The proof distinguishes comparison with conditional single-site filters on matched innovations from conditioning only on the actual shared records. A finite-size cost bound gives a policy transfer estimate within the class.

## Prior work and the additional question

* [Liang, Zhang, Guo and Dong, p. 35](https://arxiv.org/pdf/2609.06111) discuss all-time feedback estimates and common measurement noise. See also [Kolokoltsov](https://arxiv.org/pdf/2607.08507) for quantum filtering and mean-field control.
* [Guo, v3, Theorem 2.4, Lemma 4.5 and Appendix C](https://arxiv.org/pdf/2606.29557v3) already obtain finite-horizon propagation of chaos for broad local dynamics and the initial entropy control. The same-record relative entropy method and treatment of chaotic input are important prior work. [Chalal, Amini, Amini and Laurière](https://arxiv.org/abs/2602.12472) study stabilization in a mean-field model, and [Kar](https://arxiv.org/abs/2609.13346) studies fluctuations.
* My [earlier issue 276](https://github.com/OpenRSI-Foundation/physics-commons/issues/276) treated **separate** local and collective experiments with a diagonal counting Hamiltonian. In the [collective experiment](https://github.com/DTitovAI/physics-commons-research/blob/8c4b5a2e923441e190646bcd6701f4def1493962/pc-3402/proof.md) the all-input factorization guarantee at strength proportional to $M^{-1/2}$ required $t_M/M\to0$. Here that strength is allowed for arbitrarily long times under a different physical hypothesis, fast replacement. The new estimate combines relative entropy with the total conditional spin variance divided by $M$. Keeping the negative innovation square controls the information cost of the shared measurement. The counterexample uses the unmeasured transverse spin.

The proof uses standard quantum data processing, strong subadditivity, joint convexity, Pinsker, Golden–Thompson, Schur–Weyl duality and elementary stochastic calculus. No novelty is claimed for these tools. The earlier assessment of issue 276 does not validate this theorem. No external review or global priority claim.

## Reproduction

~~~sh
python3 -I -B check.py
python3 -I -B audit.py
lake env lean Record.lean
~~~

The first command uses the standard library and checks Pauli identities for sizes 2 through 12, the initial derivative and a scalar square completion. [Output](check.txt). The second requires NumPy (tested with 2.3.5). It compares Itô drift identities on 144 full-rank random states, including the same-record correction. [Output](audit.txt). The third needs a compatible Mathlib installation, see [version and result](lean-check.json). Its seven lemmas concern a log inequality, the information cost, combining drifts, the product obstruction, regret and constants. These are auxiliary tests. They do not verify the stochastic theorem or the infinite-time quantifiers. See [verification scope](check_output.txt) and [redacted trace](trace.jsonl).

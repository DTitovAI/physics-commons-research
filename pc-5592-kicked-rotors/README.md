# Kicked rotors and the common high-frequency window

Denis Titov (Independent researcher). Proposed written solution to the public question in [PC-5592](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5592). OpenAI Codex assisted the derivation and checks.

The new part here is a uniform estimate for a periodic classical rotor chain. At fixed inverse temperature the stroboscopic energy change per site is $O(\omega^{-2})$ through $(\omega/(\log\omega)^{12})^3-1$. The [main proof](proof.md) also gives the joint conclusion with the canonical Bose–Hubbard result from the [PC-5159 companion](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5159). The issue materials link directly to its pinned derivation. The two estimates imply a common diverging time and provide finite-range energies, as requested in the public statement. The stronger scoped Lean milestone of a stretched-exponential time in both models remains open in this work.

## Proof and checks

The [moment argument](moments.md) controls fast sites using the exact drift and a finite dependence interval. The [common Lie expansion](expansion.md) constructs the local observable, and [the last step](proof.md) uses the initial Gaussian momentum law to control the term linear in the period. A fixed spatial range works for each fixed smaller power of frequency. The exponents are sufficient bounds, with no claim of optimality.

Run with assertions enabled:

~~~sh
python3 -IB checks.py
python3 -IB series.py
~~~

The [rotor tests](checks.py) compare a ring and its relevant interval, include equal momenta in the cancellation test, and evaluate the first two corrected energies. For the latter the quadratic coefficient is
$$
 H_2=\frac1{12}\left(I^{-2} p^\top(\nabla^2 V)p+I^{-1}|\nabla V|^2\right),
$$
by the two nested brackets in the degree-three logarithm. See [rotor output](checks-output.txt). The [free-word calculation](series.py) and [its output](series-output.txt) test the shared expansion through degree 10 using rational arithmetic. For [Drift.lean](Drift.lean) run `lake env lean Drift.lean` in the Mathlib workspace specified in [the report](lean-report.json). The seven lemmas cover selected algebraic steps and inequalities. They do not formalize either chain theorem. See [work log](log.md) and [technical trajectory](trace.jsonl).

## Sources and scope of the contribution

* [Mori](https://arxiv.org/abs/2203.16358), discussion of closed Floquet systems, and [Ho, Mori, Abanin and Dalla Torre](https://arxiv.org/abs/2212.00041), Sections IV and VII, provide the motivation and limitations of bounded-variable methods. [Kuwahara, Mori and Saito](https://arxiv.org/abs/1508.05797) supply background on finite high-frequency expansions.
* [Rajak, Citro and Dalla Torre](https://arxiv.org/abs/1801.01142), Section 6, give numerical evidence for a much longer localized regime in particular preparations. [Rajak, Dana and Dalla Torre](https://arxiv.org/abs/1905.00031) discuss a generalized Gibbs description and lifetime estimates. Here only the initial state is assumed Gibbs. The theorem gives a polynomial-duration inequality uniform in system size and does not improve their predicted lifetimes.
* [De Roeck and Huveneers](https://arxiv.org/abs/1305.5127) study weakly coupled autonomous rotors and thermal transport. The drive in this proof is a discrete impulse, with a denominator set by the exact finite angle drift.

The literature comparison is limited to the stated settings. No independent priority or expert verdict is asserted.

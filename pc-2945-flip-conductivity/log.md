# Technical work log

13 December 2026 UTC · [Technical selection](trace.jsonl)

1. Compared the catalogue and earlier harmonic submissions with the quartic model. Checked the literature on harmonic moment methods, anharmonic current bounds and forced chains. The target on the public card is a full nonlinear energy limit. This study establishes several ingredients at equilibrium.
2. A direct odd current test can leave a zero-flip term of divergent resolvent cost. Calculated the adjacent Hamiltonian commutator on a product of momenta divided by the bond curvature. Its sign-invariant part is a gradient, and the total-current overlap is nonzero.
3. Proved convergence for fixed positive frequencies via equilibrium localization, then used parity and a monotone resolvent comparison for the Abel limit. Derived variance growth using compactness after linear rescaling.
4. With a nonconstant weight the gradient becomes a kinetic mode. Developed a replacement at linear order by shifting that kinetic variable away from centered position functions and using finite-block Gibbs integration by parts. Applied the transfer operator to remove the two endpoint positions of the block.
5. Added longer-range tests to match the harmonic current. Computed the first coefficient by Gaussian pairing and differentiated the spring stiffness independently. Ran checks.py and scales.py as in [README.md](README.md). All 480 sign patterns and the harmonic-ring calculations through size 64 passed. Switched from an unavailable Lean import to an installed one and checked six algebraic lemmas.
6. Revisited the flips-only difficulty in [Bernardin and Olla, §6.2](https://arxiv.org/pdf/1105.0493). Removing pinning allows a simpler local correction because force products telescope. Derived the low-temperature comparison and checked the tilted product measure separately. Ran unpinned.py on 480 sign patterns over three force laws, including cubic and quintic terms.
7. Repeated all three Python programs and the Lean compilation. The program outputs matched exactly. No official checker score is claimed.

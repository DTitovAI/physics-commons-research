# Detecting velocity memory in an exact magnetized plasma wave

[PC-5924](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5924) · Proposed full written answer for a specified regime and instrument. Independent review requested.

[Proof and test construction](plasma.md). The regime is a gyrotropic electrostatic slab with an exact self-consistent periodic Bernstein–Greene–Kruskal (BGK) marginal. The detector averages over space and resolves two bins of perpendicular energy with Gaussian parallel-velocity blur. First compute the trapped and signed passing orbit profiles, then project and blur. A support theorem for convolution gives the converse. Conditional entropy is maximized on the orbits. Global invariants alone cannot select the answer.

The examples agree initially in their entire spatially averaged joint velocity law. They match arbitrary prescribed finite orders of local velocity moments at **all times**, even with a nonconstant field. Nevertheless their detector limits differ. The extra constraint on the parallel marginal is substantial. The result does not solve unrestricted magnetic turbulence, the general question of irreversible Casimir loss, or a kinetic theory of power-law tails.

## Relation to previous work

* The [question in the review of Schekochihin](https://arxiv.org/abs/2010.00699), [Ewart, Nastac and Schekochihin](https://arxiv.org/abs/2304.03715) and [Ewart et al.](https://arxiv.org/abs/2409.01742) motivate the entropy and universality distinction. The model here does not assume perfect mixing over the whole plasma. See [Helander](https://arxiv.org/abs/1706.05219) on additional invariants and constrained ground states.
* [Jacob Damböck, #382](https://github.com/OpenRSI-Foundation/physics-commons/issues/382) introduced the related slab comparison with separate matched marginals, tagged invariants, bin and Gaussian observation, and a bath model. In that matched example an initial signed velocity contrast survives spatial averaging. Here it is exactly zero at the start. Passing and trapped dynamics in a persistent self-consistent potential generate the observed difference. The two-bin converse reconstructs the common trapped profile and the two passing profiles. We also separate full moment histories from the eventual readout.
* We use standard phase mixing, compare [Rioseco and Sarbach, Theorem 1](https://arxiv.org/abs/2005.05988) and [Moreno, Rioseco and Van Den Bosch](https://arxiv.org/abs/2201.07019). For the convolution support step see [Ransford](https://arxiv.org/abs/2011.05420). The signed moment construction uses the classical Prouhet–Thue–Morse partition.

## Checks

Run `python3 -IB check.py` with Python 3.9 or later, standard library only. [Recorded output](checks.txt). The integer part checks perpendicular cancellation through orders 2 to 10 and the density derivative bound. The argument for arbitrary order is in the proof.

For the numerical part m = 2. Separately for each packet we report a signed cosine detector reading divided by the initial first-bin L1 contrast in full parallel phase space, using the same spatial normalization in numerator and denominator. Thus the figures are dimensionless diagnostics, not raw population fractions. For each rectangle the code averages the cosine over the orbit at its energy. The time weight in potential coordinates is proportional to the reciprocal square root of the product of the oscillator and parallel kinetic energies. A cosine substitution removes the square-root endpoints. The script integrates the wave equation over each short spatial interval and multiplies by the Gaussian Fourier factor. The three refinements are empirical convergence checks, without rigorous error bars. Strict separation follows from the analytic proof.

Run `lake env lean Packets.lean` with the toolchain in [lean-report.json](lean-report.json). Six auxiliary statements cover the generating function factorization, level exchange, energy images and the two-point lower bound. There is no full formalization of the dynamics. Run `python3 -IB replay.py` to check the recorded file history. [Work log](log.md).

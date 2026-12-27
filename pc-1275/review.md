# Internal scope and falsification checks

[Problem statement](https://openrsi.foundation/openrsi-physics/commons/p/PC-001275/) · [Solution](proof.md)

The catalogue asks for a specified molecule and environment. It allows populations **or** coherence under variation of a control. We interpret that literally. Phase control and a short coherent scan satisfy this reading. If an experimental demonstration of long storage under a collision-rate sweep were required, this evidence would be insufficient. No such demonstration is claimed.

| Requirement | Check | Remaining boundary |
|---|---|---|
| Preparation of a hand and of parity | Conditional path amplitudes, phase reference and mixture rule in §2 | Real ensemble purity and absolute hand unmeasured |
| Splitting, weak bias, dephasing | Generator (1), perturbation (2), transfer function (3) | Environmental discrimination and bias are parameters |
| Long retention | All-time minimum test, joint estimate (4), exact limiting thresholds | Large rates may invalidate the isolated pair |
| Test under a varied control | Fig. 4b pump phases, Fig. 4a nonzero delays, two measured lines, (5) | Retrospective figure data, no raw-noise model |
| Link to storage | Necessary error and gain tradeoff (6) | Unknown gain or uncontrolled residuals prevent a categorical inference |

## Attempts to break the argument

1. **Parity phases.** A state with a relative phase of π/2 is delocalized despite balanced paths. Averaging opposite phases destroys contrast. A second pump cycle may change amplitudes and apparent phase slopes. We retain the explicit phase and distinguish a projected path from an ensemble. Flipping the sign of the bias on a balanced input is undetectable in the selected quadratures.
2. **Return versus retention.** Free evolution at one period gives the initial probability, yet the opposite hand occurs with certainty halfway through. Replacing the minimum by an endpoint throughout would fail. In the unbiased damped problem we only use the endpoint equation on the first passage branch. At the reported numerical threshold the solution is overdamped and decreasing.
3. **Slow approximation.** The bound follows from differentiation of a contraction, without dividing by an eigenvalue gap. We also checked it against a matrix Taylor propagator, with independent pure rotation and repeated-root limits. The squared norm derivative rules out a missing factor of two in the convention for the jump rate. Equal dephasing in the parity basis would be a different generator.
4. **Readout.** A fixed phase alone is a poor comparator for storage. A rank-one response can hide all motion in one direction. In (6) one projects off the entire nuisance column, which remains possible even for a singular detector. Alternatively, for any real numbers $a_j$ with zero sum and squared sum one, the corresponding weighted sum of the $z$ readings has magnitude at most $\sqrt n R_c$ by Cauchy–Schwarz after subtracting $c v_z$. Taking the supremum gives the same bound. Four rotations show sharpness only with arbitrary sampled maps. If the measured preparation could change freely between delay points, the theorem would fail even with identity evolution.
5. **Nonempty error class.** The G pump and delay records are not exact sinusoids. A 0.50 nV directional error ceiling is already too low for the nominal-frequency free G fit. The least-squares residual has minimal operator norm here because all other coefficient choices add a positive semidefinite term to its row Gram matrix by orthogonality. We give a feasible example and the minimum error required by storage. Neither the illustrative 0.75 nV nor the gain ratio 1.10 is asserted as instrument calibration. The V line alone does not exclude 99 percent at this budget.
6. **Reuse of data.** The two phase origins use only the zero-delay measurements. We use the prior spectroscopic value quoted by Sun et al., not their fitted time-domain value. The empirical pump slopes transfer imperfectly to individual channels. We include the uncalibrated unit prediction, both channels and the full error vector for the differential forecast in the output. A common phase drift cancels, an opposite drift does not. The second, affine feasibility test is deliberately fitted and kept separate.

The experiments and earlier doublet models are credited in §6. Our literature and catalogue checks did not identify a previous PC-1275 submission or the joint uniform estimate and two-scan exclusion calculation there. This search does not certify priority. No independent referee or project checker is represented by this review.

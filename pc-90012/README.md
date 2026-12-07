# PC-90012 · The first nonzero advantage of homodyne pump feedback

For fixed positive duration, detection efficiency and allowed pump cap, the optimized feedback gain in expected emitted photon number is
$$
 J_{\rm FB}(B)-J_{\rm OL}(B)=C(T,\eta)B^2+o(B^2),\qquad C(T,\eta)=\eta^2 C(T,1)>0 .
$$
The [proof](proof.md) gives a deterministic integral for the coefficient and a record-predictable recovery construction with the exact budget on every path. At T = 1 and efficiency one the coefficient is about 0.0000173060762942. This is an asymptotic statement, with no finite-budget optimization claim.

## Check

Run `python3 verify.py` and `python3 two_branch.py` with NumPy and SciPy. See [coefficient diagnostics](verify.txt) and [one-decision experiment](two_branch.txt). The first compares the explicit formula with a discretized integral operator and constrained linear solves. The second propagates nonlinear conditional moments for a feasible strategy with a single decision, integrating exactly over the two Gaussian groups up to ODE solution error. These are numerical checks of parts of the proof. This problem has no official program.

## Context

- [Kangqiao Liu, proposal 301](https://github.com/OpenRSI-Foundation/physics-commons/issues/301) supplies the measurement model, Gaussian equations, principal eigenpair and common leading term. The stated previous bound on the difference was O(B to the power 3/2).
- [Karmakar and Jordan](https://arxiv.org/abs/2504.08173) discuss continuously monitored control, including oscillator problems with fixed endpoints. [O'Connor, Ma and Genoni](https://arxiv.org/abs/2503.19151) concern feedback limits on state preparation fidelity. The present objective is total expected emitted photons subject to a pathwise pump budget.

See [log](log.md) and [technical record](trace/README.md).

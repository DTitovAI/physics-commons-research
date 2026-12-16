# Scalable annealing with continuous correction and a local-noise threshold

Denis Titov · Independent researcher · [Physics Commons PC-1412](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1412)

**Proposed full answer to the construction question under explicit noise and hardware assumptions.** A scheduled bounded-body logical anneal on $n$ qubits for time $T$ can be run directly as a continuously protected Hamiltonian evolution. From arbitrary initialization the final measurement law is within total variation $\delta$ of the ideal finite-time law. Thus any success event retains at least its ideal probability minus $\delta$. In particular the claim preserves an available ideal success margin. It does not provide an algorithmic speedup or cure an ideal schedule with vanishing success.

* At fixed physical error support $b$, sufficiently small incident noise strength per site relative to a fixed correction rate suffices, even for coherent noise with a shared quantum bath. The threshold for that strength is independent of $n,T$. Classical output faults can also have a fixed positive rate under the specified set bound.
* In correction-time units, each logical block needs $O_b(1+\log(n(1+T)/\delta))$ spins. There is constant extra preparation time. Correction is concurrent with the anneal.
* This assumes **native collective controls**. The Hamiltonian weight and the support of conditional cooling grow logarithmically. A dense description of these controls can be polynomially large, with inverse-polynomial absolute calibration requirements for unrestricted collective errors. There is no claim of a constant threshold for arbitrary faults in those collective primitives or of an implementation with fixed two-body controls.

## Argument

1. [Model, explicit estimate (1) and construction](architecture.md). Use a pure code and a minimum-weight Pauli for every syndrome. Prepare the logical plus product by temporarily including a logical check, remove the check, and evolve with a lifted scheduled Hamiltonian. The engineered reservoirs select one-site moves that reduce error weight.
2. [Proof](proof.md). A scalar exponential moment of the syndrome distance bounds its tail even with coherences. The adjoint logical evolution is insensitive on all low-weight rows and columns. This gives an integrated output-event bound, with separate terms for initialization, the final physical measurement and control precision.
3. [Resources](resources.md). Deterministic code selection, programming and accuracy costs, obstruction tests and flexibility to let the engineered reservoir resolve different syndromes.

## Prior work and claim boundary

[Preskill, §6.3](https://doi.org/10.22331/q-2018-08-06-79) discusses robustness as the system size grows, even allowing considerable overhead. [Abel, Constantin and Nutricati, p. 20](https://arxiv.org/abs/2605.06857) discuss the absence of a general fault-tolerance result for quantum annealing. The card asks for an architecture with stated noise assumptions and costs. The theorem addresses that existential formulation. A hardware-wide theorem for imperfect devices of fixed control weight is a stronger goal.

* [Calderbank and Shor](https://arxiv.org/abs/quant-ph/9512032) provide the coding background. [Vy, Wang and Jacobs](https://arxiv.org/abs/1210.8007) and [Young, Sarovar and Blume-Kohout](https://arxiv.org/abs/1307.5893) give the error-transparent and protected-Hamiltonian principles. [Sarovar and Young](https://arxiv.org/abs/1307.5892) study population dynamics and cooling in adiabatic computation.
* [Lebreuilly et al.](https://arxiv.org/abs/2103.05007) already combine autonomous correction and logical Hamiltonians, with suppression to a specified order in the strong-recovery regime. Such an order statement alone leaves the dependence of the constants on a growing code to be controlled. [Shtanko et al., Theorem 1](https://arxiv.org/abs/2308.16233) bound errors for strictly error-reducing autonomous recovery. A bound in terms of the whole noise generator relative to a recovery scale need not yield a fixed per-site threshold with growing blocks.
* The proposed contribution is an explicit size-uniform output bound for the scheduled computation, including preparation and noisy readout, using a recovery drift proportional to the current weight, a fixed rate per enabled move, and a band estimate for coherent and dissipative perturbations. I request independent review of both the mathematics and the comparison with prior results.

## Reproduction

With Python 3.12 and NumPy 2.3.5 in the material directory run

```sh
python3 -B check.py
python3 -B stress.py
```

[Output](checks.txt) covers the first command. [Threshold.lean](Threshold.lean) checks selected algebra and inequalities with Lean 4.35.0 and Mathlib via `lake env lean Threshold.lean`. [Test scope](log.md) and [selected technical record](trace.jsonl) accompany the proof. No full formalization or independent verification is claimed.

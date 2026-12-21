# Scope and internal checks for PC-5263

## How the result addresses the [question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5263)

* Section 1 of the [proof](submission/proof.md) separates a common symmetry of preparation, dynamics and observation from a symmetry of the microscopic equations alone. It covers time shifts with spatial or polarization operations. Matrix elements of the prepared state matter even at fixed populations. The linear test gives a converse on a specified finite invariant space with concatenable interactions.
* Sections 2–3 give an explicit classification in a quantized high-harmonic model, including sufficiency over a stated family of devices and a sharp moment supremum. Section 4 deals with squeezed and coherent pumps, inversion breaking, an unobserved atom and passage to the classical coherent limit. The two-state conversions distinguish photon statistics from squeezing and from entanglement.
* The general projection imposes necessary rules. The explicit sufficiency in (3) assumes arbitrary sequences of the specified controls, including diagonal terms. It gives no lower bound on production in a given material. The family includes a linear polarization example, while Section 1 also gives the circular polarization rules. Mean harmonics can survive the classical scaling even when the particular pair terms in that scaling disappear.

## Tests aimed at failure

1. Take a pump with exactly two photons and only the second harmonic. Its intensity has zero charge and its bare energy cost is two. Yet a lone second-harmonic photon violates combined parity. Four pump photons suffice. A check over orders 2 through 5 up to energy 24 finds 512 such false permissions when the spectator is omitted. The direct matrix-element test agrees with (3) for all 25,861 cases, including tests of both signs of the energy difference.
2. Linear shifts alone have only five distinct differences for 2,472 edges. The full linear and quadratic data separate every edge in this sample, including different energies. Connectivity is checked against all configurations with allowed parity. The general argument uses the vector and symmetric outer-product differences. The phase-alignment argument applies along a path for a **single** objective. Simultaneous maximization of different moments need not follow.
3. With a two-photon superposition the variance crosses the vacuum value at probability 1/3. Dephasing preserves counts. In the example with an excited atom an initial draft used an inconsistent level spacing. The final spacing is two pump units. Summing the field and atomic energies and multiplying their parities verifies both conservation laws. The unit-spacing choice fails inversion at all 17 even orders checked.
4. The finite checks do not control a tail. The proof uses a uniform weighted coherence bound for the reachability test and a separate polynomial moment estimate with a Poisson tail for the coherent limit. In particular a state-vector error by itself would be insufficient to control unbounded moments.

## Comparison and attribution

[Submission #337](https://github.com/OpenRSI-Foundation/physics-commons/issues/337) and its [earlier proof](https://github.com/DTitovAI/physics-commons-research/blob/58dd48e80ea37232efbf213cbc742f2657d20a5e/pc-5263/proof.md) use cyclic symmetry and infer minimum photon budgets from specified output correlations. Ren Asagiri's #1117 is credited in the [catalogue](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5263) for incomplete pair matrices. The comparison for #1117 is limited to the listed result and an archived issue text. Attempts to retrieve its pinned proof returned HTTP 404. The new question addressed by (3) and (4) is what a given incident density matrix can generate using a specified interaction set. No priority claim is made for the projection, the control technique, or output matrix completion.

The following are relevant context from a targeted literature search at title and abstract level. The arguments used above are included in the proof.

* [Floquet selection rules](https://arxiv.org/abs/1706.01087), [optical symmetry](https://arxiv.org/abs/2503.19433) and [modes of asymmetry](https://arxiv.org/abs/1312.0680) motivate the symmetry projection. [Quantum controllability](https://arxiv.org/abs/quant-ph/0110147) provides background on transition separation.
* Work on [bicircular fluctuations](https://arxiv.org/abs/2603.24377), [solid-state harmonics](https://arxiv.org/abs/2605.28236) and [bright squeezed pumps](https://arxiv.org/abs/2609.20559) is relevant when comparing mean fields and fluctuations. The effective family here makes no quantitative prediction for those experiments or material models.

These are internal checks. Independent scrutiny of reachability across many sectors and of the model scope would be particularly useful. The search does not establish global priority.

# PC-2430 · Inertial graphs below the 17/12 threshold

Denis Titov (DTitovAI), Independent researcher. Developed with OpenAI Codex.

**Proposed full written answer to the [public question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2430).** On the square two-torus a prepared equation has a finite-dimensional invariant Lipschitz graph with exponential tracking for **every** $\beta>5/4$. The witness $\beta=4/3$ lies in the requested interval and works for every positive viscosity and every force of the prescribed class.

1. [Preparation and paired spectral estimate](proof.md). The mean-zero factor rules out a zero convolution shift. For a nonzero shift, points of given detuning lie on an affine line. Retaining both spectral distances allows us to sum over shifts before choosing a single cut.
2. [Graph, invariance, tracking and a reconstruction bound](graph.md). The nonlinear contraction takes place between two differently weighted norms. Tracking follows from a whole-line problem with one specified jump.
3. [Work log](log.md), [scope of verification](check_output.txt), [redacted record](trace.jsonl).

**Scope.** The graph is for a prepared system and contains bounded complete trajectories of the original system inside the agreement set. The argument does not give an inertial manifold at the endpoint $5/4$, for the ordinary two-dimensional Navier–Stokes equation at exponent one, or for general three-dimensional turbulence. There is no claim that $5/4$ is optimal.

**References.** [Yanqiu Guo, Theorem 2.2, Section 3.3 and Proposition 3.9](https://arxiv.org/pdf/2401.14642) for the prior exponent, convention on preparation, and Fourier cutoff. [Sergey Zelik, Section 2](https://arxiv.org/pdf/1303.4457) for whole-line inversion, invariant graphs and tracking. Lattice counting, the two-distance estimate and the needed weighted mapping bounds are derived here. The project statement names a sufficient existence target. No claim of priority follows from that statement or our search.

**Checks.** Run `python3 -I -B check.py` and compare [the transcript](check.txt). These finite examples check the logic of the counting, including equal squared radii. They do not certify an infinite cut or a numerical dimension. Run `lake env lean /path/to/Pairs.lean` in the Mathlib revision indicated by [the compiler report](lean-check.json). [Pairs.lean](Pairs.lean) contains seven supplementary implications. No complete formalization, independent referee decision or official score is claimed.

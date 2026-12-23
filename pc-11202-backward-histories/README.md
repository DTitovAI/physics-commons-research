# PC-11202 · Scalar large-d equations for stochastic Navier–Stokes correlations, response and spectrum at every fixed perturbation order

**Partial result.** A scalar system for backward trajectory differences generates the large-d coefficients of the two-time trace covariance, mean transverse impulse response and radial energy spectrum. At each fixed order the error is O(1/d) for the stated observables and smooth spectral tests. With F the Laplace transform of the stirring measure in squared radius and g the nonlinear coupling, the stationary coincident branch satisfies Φ''(z) = 2 g² z F(Φ(z)), Φ(0) = 0, Φ'(0) = 2ν. The scalar system admits a real continuation at every nonnegative g² for ν > 0. It has a positive equal-time spectrum, exact energy balance and a joint small-viscosity, small-separation transition. Its inviscid cumulative trace spectrum above radius K is asymptotic to an explicit constant divided by K.

Use angular reduction only for independent noise directions. Prove a characteristic-function recursion on finite forests of backward paths. Two observations on one branch have a different splitting time from two separate branches. Their difference produces the stationary cancellation.

The tail is a theorem for the continued scalar model. The constants in the angular estimates depend on perturbation order. A dimension-uniform reconstruction at fixed nonzero coupling for the actual forced Navier–Stokes dynamics, especially at high Reynolds number, remains open.

## Reading and verification

[Proof](proof.md) · [Stationary analysis](stationary.md) · [Scope and internal review](review.md) · [Work log](log.md) · [Technical selection](trace.jsonl)

Run the checks from this directory using Python 3 with the standard library.

    python3 -I -B check.py

A direct enumeration of generator histories with pressure projections agrees with the scalar calculation in exact arithmetic through order four for both one-shell and two-shell injection. [Recorded output](checks.txt). The calculations illustrate and check portions of the argument. The task has no automatic checker. The mathematical derivations require expert assessment.

## Sources

[Task](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11202) · [Fournier, Frisch and Rose](https://doi.org/10.1088/0305-4470/11/1/020) · [Adzhemyan et al.](https://arxiv.org/abs/0809.1289) · [Field theory review](https://doi.org/10.1007/s40766-025-00064-5) · [RG obstruction study](https://arxiv.org/abs/2610.01507) · [Laplace tail theorem, p. 10](https://web.stanford.edu/~lindrew/PIMS-percolation.pdf#page=10)

## Record

OpenAI Codex assisted in deriving, drafting and checking this work. The technical selection includes dated notes, file snapshots, retrieval metadata and a verification run. It is not a full session export. Some searches, drafts, commands and intermediate outputs are absent. Personal information is excluded.

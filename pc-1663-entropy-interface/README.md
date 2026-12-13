# PC-1663 · A stationary interface forces loss of boundedness

**Denis Titov · Independent researcher**

**Start with the [main proof](main.md).** I propose a negative answer to the universal question on the [Physics Commons card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1663). It asks for existence for every qualifying system and datum, or one counterexample. All states of the example are allowed. The flux is smooth, its three speeds are distinct, and its entropy Hessian is positive definite everywhere. The compact step datum precludes a bounded solution already on the strip from time zero to two. This is a written mathematical claim for review.

The proof uses the weak vector Cauchy identity and one entropy inequality tested **strictly inside** positive time. In particular it does not infer convergence of initial energies from weak convergence of the conserved variables. A linear transport on the left supplies the missing entropy information along a vertical segment inside spacetime. On the right a singular expansion must agree with any bounded competitor. The proof handles arbitrarily large competing states by an error coefficient smaller than the rate at which the affected region shrinks. The third field is stationary. The theorem imposes no uniform hyperbolicity gap at infinite state and makes no claim about non-isentropic Euler.

## How to check the argument

1. In Sections 2–3 differentiate the inverse flux at fixed stationary variable. Then differentiate the last entropy derivative at fixed two-component entropy gradient. This tests the scalar Schur complement, including the sign of the mixed flux term.
2. In Section 4 check the orientation at the interface directly by integrating over the known side. The first datum jump in the second component reaching the interface near time one is at $x=-1/3$. No entropy is tested at the original initial line.
3. In Sections 5–7 only the dual coefficients of the comparison have to be Lipschitz on positive side-time strips. The comparison state itself has a logarithmic singularity. The error vanishes outside a strip of width $2s$, so the integrable power needed at the vertex is obtained before passing to the vertex.

There are two optional appendices about **a different analytic flux**, independent of the main theorem. [Companion A](proof.md) has three genuinely nonlinear fields and a sharp expansion threshold under the entropy Cauchy convention with an initial entropy term. [Companion B](selection.md) identifies the full measure limit of identity viscosity for its critical and supercritical steps, including an atom of size $2(A-\log 2)t$. These stronger structural features are asserted only for the companion system.

## Context and sources

* [Bressan, One Dimensional Hyperbolic Conservation Laws, Definition 2.2 and Sections 4 and 8](https://arxiv.org/pdf/2310.16707) discusses large-data difficulties and the limited general theory in $L^\infty$. The precise universal quantifiers here come from the PC question. Its counterexample leaves the intermediate-domain semigroup question in Bressan's Open Problem 5 separate.
* [Young, The p-system II, The Vacuum, Theorem 1](https://www.impan.pl/shop/en/publication/transaction/download/product/86603) and [Miroshnikov and Young, Section 4.5, equation (44)](https://arxiv.org/pdf/1608.07746) provide the classical background for the finite integrated speed, separating rarefactions and stationary volume atom. I make no priority claim for this mechanism. An explicit unbounded Riemann candidate alone would not rule out other bounded competitors.
* [Jenssen, Blowup for Systems of Conservation Laws](https://pure.psu.edu/en/publications/blowup-for-systems-of-conservation-laws/) and [Baiti and Jenssen, abstract](https://www.aimsciences.org/article/doi/10.3934/dcds.2001.7.837) give earlier blowup constructions. My argument uses one expanding profile across a stationary interface and excludes all bounded competitors satisfying the single prescribed entropy inequality.
* [Talamini, Definition 2.2](https://arxiv.org/pdf/2507.18427) and [Strong traces for solutions of two-by-two nonlinear hyperbolic systems, Definition 1.7](https://arxiv.org/pdf/2606.23497) explain a stronger finite-entropy hypothesis. The proof here does not assume control of the production of every entropy.
* The new construction proposed for checking combines the inverse flux, global convexity via clipped distant tails, a positive-time entropy boundary and the singular comparison. The cited results provide context. No external theorem giving uniqueness or nonexistence for this system is assumed.

## Reproduction

Run these commands from this folder, using the Mathlib project recorded in [lean-report.json](lean-report.json) for the last command. If using a separate Mathlib checkout, run the last command there with the source file's full path.

~~~sh
python3 -IB check.py
python3 -IB diagnostic.py
lake env lean Expansion.lean
~~~

[Exact checks](check.py) and [output](checks.txt) cover rational interface data, fan identities, orientation, and the uniform Schur estimate. [Numerical tests](diagnostic.py) and [output](diagnostic.txt) check physical-coordinate differentiation and a companion mass balance. The [22 Lean lemmas](Expansion.lean) check selected calculus and algebra. The distributional and limiting arguments are written proofs. There is no formal certification of the full claim or benchmark score. See the [log](log.md), [selected Codex calls](actions.jsonl) and [technical record](trace.jsonl).

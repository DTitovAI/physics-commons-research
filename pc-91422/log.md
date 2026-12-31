# PC-91422 · Research log

31 December 2026, UTC. Denis Titov (DTitovAI).

## Question and prior work

Can a global boundary minimizer have several disjoint intervals of maximal downward acceleration? The target is to exclude those intervals without fixing the period before taking a large acceleration limit.

Zhang and Cui [#14083](https://github.com/OpenRSI-Foundation/physics-commons/issues/14083) prove large-acceleration uniqueness at each fixed period. Xie [#15302](https://github.com/OpenRSI-Foundation/physics-commons/issues/15302) gives the feasibility threshold, switching multiplier and a fixed-period result near onset. I use the one-block matching construction and rigidity in [#16029](https://github.com/OpenRSI-Foundation/physics-commons/issues/16029) by gitchw. The latter leaves exclusion of several negative blocks open.

## Development

An attempt to vary several switching times left the sign of the mode response unresolved. I instead used the mode as a spatial coordinate on the one-block branch. Matching both endpoints required comparison across periods. Deriving the cost derivative identified the necessary tangent bound. The comparison coefficient can turn negative near onset. A two-harmonic trial excludes the flat competing modes in an explicit region. For the remaining large-acceleration limit, the normalized log mode has oscillation at least three. Equality implies triangular repetitions. Strict cost improvement excludes repetitions away from onset, while the limiting switching primitive controls the onset itself.

## Verification and scope

Rational arithmetic checks the finite example, Fourier moments and selected polynomial identities for the threshold limit. Floating quadrature checks the tangent intercept and the derivative at 13 parameter choices. The proof of uniformity is analytic.

The absolute cutoff $A_0$ is not quantified. The explicit two-parameter test has a period restriction. General bounded acceleration outside the proved regions remains open. Please check the tangent identity and equality case in §§2–3 and the joint limit in §§6–7.

OpenAI Codex assisted with research, derivation, drafting and checks. Python 3 and pypdf were used during research. JavaScript was used for exploratory numerical calculations. The comparison used the public catalogue, submission titles and bodies, and the references listed here. Git was used for packaging.

Partial redacted selection from a Codex session export and the contemporaneous research log. Includes dated tool excerpts, source records, working notes, proof drafts, program inputs and outputs. Private details and local identifiers removed. Intermediate conjectures and attempted bounds in the record are superseded by the linked proof. See [trace.jsonl](trace.jsonl) for UTC records. The checks are internal.

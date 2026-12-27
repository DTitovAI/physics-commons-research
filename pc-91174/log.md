# PC-91174 · Work log

27 December 2026 UTC. The accompanying [technical record](trace.jsonl) contains selected work events and checks with UTC timestamps. The earliest included item is not necessarily the beginning of the search.

## Target and prior work

The characterization alternative in the question, for all compact convex plates of area π and every orientation. The construction specifies the sharp number and an attaining plate, with no uniqueness claim.

[Proposal #10565](https://github.com/OpenRSI-Foundation/physics-commons/issues/10565) by Xinglang Zhang and Zhiqing Cui proves existence, rules out ellipses and gives 9.81209 < D_* < 10.39573. I use their force duality, projection formula, diameter argument and scalar comparison. The initial identifier check found no matching solution. A refresh before submission identified [Qingyun Qian, #11061](https://github.com/OpenRSI-Foundation/physics-commons/issues/11061). The previously recorded draft of §§1–5 is retained. The introductory credit and comparison have been updated after reading the [pinned proof](https://github.com/QingyunQian/OpenProblemHunter/blob/8460cf2e0d792eeb851c063786add5e9868ec56c/problems/PC-091174-solution/proof.md).

## Derivation and tests

The original projection bound suggested a test against second moments. I used numerical angular averages for candidate coefficients, then verified the final choice using rational polynomials. For the exact characterization, an arbitrary discretization of the force has no uniform rate near the boundary. Splitting the two matrix-weighted Fourier sums gives a one-sided contraction, so shrinking about the inball supplies the missing bound. A nested test of finite prefixes replaced an arbitrary choice of convergent subsequence.

Two separate calculations check the numerical bounds using the standard library. The polynomial computation also certifies convexity. The second uses Laurent series and a multiplier factorization, then runs finite Fourier and cell diagnostics. The convergence assertions are proved analytically.

## Scope check

The full claim is in the stated characterization sense. The drag brackets have explicit error. No rate for the outline, uniqueness, elementary shape or practical complexity of the enumeration is claimed. The large enumerations were not run. The numerical interval uses short rational certificates.

See the [review](review.md) for possible failure modes. The catalogue specifies expert assessment. The supplied programs are internal checks. No official computational verdict or outside confirmation is claimed.

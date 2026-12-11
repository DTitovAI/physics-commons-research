# Work log · 11 December 2026

- Compared the preparation to Hayashi’s earlier state with equal sector probabilities. For 100 spins its actual worst-case weight is 1/5151, versus the proven optimum of 1/2601. The separate, coarser domination bound of Hayashi and Tomamichel gives 1/176851 when applied directly.
- Compared the public choice of a scalable family against the registered even-square model. Reused magnetic labels and Dicke vectors from earlier work on symmetric spin chains; the representation theory and the preparation circuits are credited in the proof.
- Counting one copy of each spin representation gave an inverse-polynomial ground-space weight. Averaging exact two-body antiferromagnets in different fields proved the minimax upper bound for a fixed preparation. A coherent spin product exposes the obstruction for fixed pure trials.
- Tested the symmetry assumption by adding weak pair couplings that choose a perfect matching. Uniform averaging gives the inverse Catalan number for the best guarantee independent of the matching, even as the perturbation tends to zero. This quantifier is essential: a known matching can itself be used to prepare its ground state.
- Verified 49 spin vectors, 45 field/sector cases and 149 eigenvalue equalities or inequalities for at most six spins, using rational arithmetic. Verified every matching for 2, 4, 6 and 8 spins. Four elementary Lean lemmas compiled locally.
- Built the exact four-spin square with nearest and diagonal couplings. The ground energy is −7/4, gap 1, and either Néel product has weight 1/3. The general square lacks the required site permutation symmetry. The official checker reported the missing full lattice theorem, with no score.

[Replay transcript](trace/verification.jsonl) · [Public source records](trace/sources.jsonl) · [Redacted research tool events](trace/activity.jsonl)

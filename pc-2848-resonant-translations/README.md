# PC-2848 · Continuous first integrals of the bilinear torus Hamiltonian are constant on joint energy and momentum levels

**Proposed full solution.** The global continuous first-integral question for all $n\ge3$ at fixed $\varepsilon\ne0$, with every nonzero Fourier mode of the real analytic potential present. This includes all resonant momentum values and $q=0$.

Every continuous first integral is constant on each joint level of $(H,q)$. Cyclic-angle invariance follows from the proof. At a dense set of frequencies two Fourier primitives straighten the motion on momentum graphs. Near a simple resonance, changing the angle by a quantity proportional to the resonant divisor produces a finite momentum translation along the resonance vector. A summable slab estimate controls every other Fourier mode. Continuity extends these translations to multiple resonances, and rational approximation then covers each momentum hyperplane. The last step treats equal potential values at zero frequency without dividing by the frequency.

The invariant is defined on the whole phase space. This argument does not prove transitivity on individual reduced energy levels. The finite-mode calculation only checks identities and limiting signs.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script tests a six-mode example with a second harmonic, both coupling signs and signed displacements. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-2848](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2848) · [V. V. Kozlov, Russian Mathematical Surveys 80 (2025), 743–761, (1.7), §5 and question 3°](https://doi.org/10.4213/rm10261e)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated. For the Green-energy work the shared technical excerpts include both companion arguments.

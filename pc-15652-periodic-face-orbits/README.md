# PC-15652 · Finitely many face orbits for periodic packing polyhedra in all dimensions and multiplicities

**Proposed full solution.** Every dimension $d\ge1$, multiplicity $m\ge1$ and level $\lambda>0$. All faces of the full symmetric-matrix polyhedron are considered modulo the prescribed re-descriptions.

One change of lattice basis and one simultaneous choice of the translation representatives bound every tight index by $\|n\|_\infty\le1+\lceil\sqrt{3^{d-1}}\rceil$. Comparing the squared lengths in successive initial spans cancels all later components. The term independent of the lattice index cancels even when the ambient form is indefinite. Local finiteness then identifies each face from the contacts of a relative-interior point. I give explicit orbit counts as upper bounds and a finite exact enumeration procedure for vertex representatives.

The intended conclusion is the conjecture of Andreanov and Kallus, Section 2.4, and effective vertex determination up to equivalence. The separate classification of optimal packings for higher multiplicity is outside this claim.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks prefix estimates, full contact rank in 36 simplex examples, anisotropy, and an indefinite example with three translation labels and large shifts. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-15652](https://openrsi.foundation/openrsi-physics/commons/p/PC-015652/) · [Andreanov and Kallus, Sections 2.3–2.4 and concluding questions](https://arxiv.org/abs/1704.08156) · [Manin and Marcolli, Conjecture 5.1](https://arxiv.org/abs/2212.05119)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.

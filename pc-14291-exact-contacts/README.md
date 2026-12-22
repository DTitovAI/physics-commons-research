# PC-14291 · Continuity and periodic approximation outside a countable set, with a contact criterion in hyperbolic three-space

**Partial result.** [Problem statement](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14291) · [Proof and scope](proof.md) · [Tests of hypotheses and limiting arguments](review.md)

Except possibly at countably many positive radii, optimal coverage in $\mathbb H^3$ is continuous and equals the supremum for periodic packings of the same radius. Both conclusions also hold at a given radius if some invariant optimizer has at most six exact contacts per ball. More generally, in dimension $n$ the right jump of the optimal center intensity is bounded by $\sup_T(e(T)-n\rho(T))$ for every invariant optimizer, with $T$ ranging over jointly invariant random subsets of centers and $e,\rho$ counting internal contacts and centers per volume.

No exceptional radius is exhibited or ruled out in general. A bound on the mean contact degree of the whole population alone does not suffice for the subset argument. Equality of suprema does not assert periodic attainment.

## Method

Model strictly separated packings on finite covers using the lattice approximation theorem. Assign contacts to endpoint slots, thin the graph and compare the traces of the rigidity and stress kernels. Exponential motion creates strict separation, with a second transverse correction for equal axial slides.

## Comparison and attribution

I found no earlier solution for this PC number in the submissions checked. Bowen, Michelen and Perkins already suggest the finite-action approximation route. The contact bound and the fixed-radius criterion are separate from this group-theoretic input.

[Scope and review notes](review.md) · [Bowen, Michelen and Perkins, Question 62](https://arxiv.org/pdf/2607.23873#page=38), [Frigerio, Löh, Pagliantini and Sauer, Proposition 3.10 and Corollary 3.11](https://loeh.app.uni-regensburg.de/preprints/parsimvol_asph.pdf#page=16), [Bowen and Radin](https://web.ma.utexas.edu/users/radin/papers/hyper.pdf).

## Reproduction

Run from this folder.

~~~sh
python3 -IB check.py
~~~

Compare with [checks.txt](checks.txt). There are 3,454 matching comparisons, 3,125 Hessian checks and 12 tests of equal axial slides. These test finite steps only. The infinite-volume and finite-cover arguments require mathematical review.

[Technical log](log.md) · [Selected technical records](trace.jsonl) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI

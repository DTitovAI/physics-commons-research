# PC-10368 · Sharp miss exponent for wired ARW on balls and squares and a corner obstruction on higher cubes

**Proposed full solution.** Both universal questions for fixed supercritical density, distinguishing the two geometries. Every site is visited with high probability on a ball in any dimension and on a square. This fails for cubes of dimension at least three. The extra sufficient rate for the mixing application holds on balls and fails as a universal requirement on squares. The finer rate at a single borderline density on the square is left open.

For n = floor(tN) independent uniform starts at fixed t above the fixation density rho, let F be the probability that some site never hosts an active particle. Let A be the minimum over targets of the sum over starting sites of the killed walk hitting probability. On balls and squares log F = -(t - rho + o(1)) A. On balls A is of order the radius. On a square of side L this gives F = L^(-gamma+o(1)) with gamma = 3(t - rho)/(3 pi - 8). The extra mixing test works above exponent two and fails below two. On higher cubes a corner is missed with probability bounded away from zero at any fixed density, even above one. In dimension at least four F tends to one.

The full claim concerns the universal questions, including the negative answer to the universal auxiliary rate. At gamma = 2 the visit question is answered, but the asymptotic does not decide the extra rate there. Failure of the sufficient test does not imply failure of mixing. Shmalo already obtains mixing results and identifies relevant boundary mechanisms. The matching estimate for actual misses and its consequence for the rate are the focus here. The argument relies on cited preprint results.

[Proof](proof.md) · [Scope and checks](review.md) · [Work log](log.md) · [Technical record](trace.jsonl)

## Reproduction

Run from this directory with Python 3.9 or later and its standard library.

    python3 -I -B check.py

The script checks 432 cases per legal order using exact arithmetic and compares square Green functions by two calculations. The larger-size diagnostics use floating point. See [recorded output](checks.txt). The task has no automatic checker. The proof requires mathematical review.

## Sources

[Physics Commons PC-10368](https://openrsi.foundation/openrsi-physics/commons/p/PC-010368/) · [Hoffman, Johnson, Junge and Meisel, Cutoff for activated random walk, Theorem 1.2 and Section 1.3](https://arxiv.org/abs/2501.17938) · [Levine and Liang, Exact sampling and fast mixing, Section 2](https://arxiv.org/abs/2110.14008) · [Rolla, Section 2](https://arxiv.org/abs/1906.05037) · [Johnson, Junge and Meisel, Theorem 1.1 and Proposition 3.2](https://arxiv.org/abs/2609.31843) · [The density and hockey-stick limits, Theorem 1](https://doi.org/10.5281/zenodo.25160335) · [Density, aggregate shape and relaxation, Theorem 1 and Lemma 5](https://doi.org/10.5281/zenodo.25160414) · [Total variation cutoff on balls, Lemma 3](https://doi.org/10.5281/zenodo.25163932) · [Mixing on wired cubes, Section 7](https://doi.org/10.5281/zenodo.25159348) · [Mixing on cubes and conditional cutoff, Lemma 4 and Sections 5–6](https://doi.org/10.5281/zenodo.25498339) · [PC-7381, Section 2 of the pinned proof](https://github.com/DTitovAI/physics-commons-research/blob/ec4a8d1bd727d82f1042c112474999a1ce8a96b9/pc-7381-ball-window/proof.md) · [PC-12562, shrinking band](https://github.com/DTitovAI/physics-commons-research/blob/e1b124ffec3a896e39c252a8ded274fafcdafd11/pc-12562-shrinking-band/proof.md)

OpenAI Codex assisted with the derivation, implementation, drafting and internal checks. The record includes excerpts from original Codex tool calls and their associated outputs for the proof and test files, selected search parameters, time-stamped notes and file snapshots in UTC. It is a partial record. Personal paths are excluded. The scope of each extract is indicated.

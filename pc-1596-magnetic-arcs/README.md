# Two magnetic arcs and circular rigidity of integrable billiards

Denis Titov · Independent researcher · [PC-1596](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1596)

**Partial result for mathematical review.** A smooth Jordan table has Larmor radius $0<r<r_0(\gamma)/2$. Its collision annulus is topologically foliated by invariant essential circles. No polynomial integral, differentiable foliation, or global twist assumption is imposed. Can the boundary have any shape other than a circle?

1. **Contact theorem.** Suppose an open disk inside the table has radius $a$ and is tangent to the boundary at every vertex of a regular $m$-gon on its circumference. If $a\sin(\pi/m)<r$, then the table is the disk. This [geometric argument](geometry.md) requires neither a small deformation nor global convexity or rotational symmetry.
2. **Local theorem.** Normalize the limiting disk to radius one. For each limiting Larmor ratio $\rho_*$ in $(\sin(\pi/10),1/2)$ outside a finite set of algebraic numbers there is a neighborhood of that disk and ratio, in smooth shape and field parameters, in which total integrability implies circularity. The [analytic reduction](local.md) and [exact algebraic proof](jets.md) use both physical arcs of one chord. The exceptional set may be empty. We do not identify its exact members.
3. **All ratios near a disk.** For any $0<\rho_*<1/2$, choose $Q\ge7$ with $\sin(\pi/Q)<\rho_*$. After centering, rescaling and dividing by the sup norm, any nonzero limiting deformation has Fourier modes only in $2\le |j|<Q/2$. This implies local rigidity without algebraic exceptions for rotational symmetry of order at least $Q/2$. For example, at $\rho_*=0.4$ take $Q=8$ to cover fourfold symmetry. The proof is in [Section 4](local.md).

General distant tables without the contacts, and local rigidity without restrictions at every strong field, remain open here. The assumptions include the usual local product charts implicit in a foliation. We make no claim about arbitrary partitions lacking that structure.

## Relation to previous work

* [Bialy, Mironov and Shalom](https://arxiv.org/abs/2001.02119) study strong-field magnetic billiards and polynomial integrability. The total-integrability question is stated as [Misha Bialy's Question 1](https://arxiv.org/pdf/2602.12896#page=1).
* [Bhandari](https://arxiv.org/abs/2609.18937) proves strong-field rigidity with a first integral polynomial in velocity. [Wu's later manuscript](https://aixiv.online/abs/2612.02323) announces a result for arbitrary nonzero fields under polynomial integrability. We use neither conclusion. We assume a rotational foliation and restrict the geometry or the neighborhood instead.
* The use of resonant harmonics has analogues in [Huang, Kaloshin and Sorrentino](https://arxiv.org/abs/1705.10601). Compare also [Bialy and Tsodikovich](https://arxiv.org/abs/2106.06956) on symmetry in several billiard models. The common signed chord area term and the two opposite twists in our argument come from the magnetic model.

## Verification

Read [geometry.md](geometry.md) first. The contact theorem and the all-ratios obstruction need no computer algebra. For the local theorem read [local.md](local.md) and [jets.md](jets.md), then run the following with Python 3.12 and python-flint 0.8.0, keeping assertions enabled.

    python3 -B check.py

Compare the output with [checks.txt](checks.txt). [jets.py](jets.py) constructs the polynomials, and [check.py](check.py) constructs the matrices, checks their ranks and runs separate scalar tests. The reduction is over one prime. It proves generic rank by a nonvanishing minor, without any statistical inference about real radii.

[Branches.lean](Branches.lean) was checked in an existing Lean 4.35.0 environment with Mathlib, using the command in [lean-report.txt](lean-report.txt). It covers scalar sign, cancellation and pure-power lemmas only. There is no complete formalization of the registered Lean target or official checker verdict here.

See the [development log](log.md), [technical selection](trace.jsonl) and [file digests](SHA256SUMS). OpenAI Codex assisted with research, derivations, calculations, tests and drafting.

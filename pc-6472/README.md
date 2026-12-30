# PC-6472 · What picks the state at a past null end of inflation?

**Proposed answer for a specified class.** A contracting universe with a distant dust-like scalar regime, two canonical rolling fields and a regular null passage selects one expanding orbit up to isometry. In the example the other possible exit would have a distinct limiting pressure-to-density ratio. There is a layer-free weak alternative, so the degree of regularity does real selection work.

* [Proof](proof.md) §§1–2 specify the physical input. Sections 3–5 derive the restricted modes, select the parent and check the expansion hypothesis. Sections 6–9 determine the data without assuming how to identify generators and give the weak counterexample and global extension.
* [Proof](proof.md) §11 proves a necessary and sufficient mass condition in a wider family with stronger regularity. Section 10 is an optional conformal test field result. Section 12 compares earlier work.
* [Internal audit](audit.md) details rival continuations and alternative checks of the fragile curvature calculation.
* [Log](log.md) and [technical extracts](trace.jsonl) give the development record. Drafts there are superseded by the final proof.
* [Observer test](observer.md) derives a local measurement criterion at the tuned mass, its limits when the mass varies and a stronger criterion for that wider interval. The derivation uses the affine distance to the join.
* [Comparison and sources](proof.md) §§10 and 12 include the earlier hilltop exponent of [Nishii and Yoshida](https://arxiv.org/pdf/2105.12339#page=19), related horizon constructions and both earlier catalogue submissions. Our claim concerns selection by the nonlinear two-sided continuation.

## Reproduce the checks

Run the following from this folder with Python 3 and assertions enabled. Only the Python standard library is needed. The numerical integrator is included.

    python3 -IB check.py
    python3 -IB observer.py
    python3 -IB trajectory.py

Compare the first output with [check.txt](check.txt). The twelve signed jets use two exponents, three transverse masses and two signs. The compactification check uses 36 choices per point and four relative directions. The second calculation uses rational arithmetic in a different variable, see [observer.txt](observer.txt). It includes deliberate errors in orientation and the affine change of clock as controls. The last run is a floating-point integration of the irrational-tail example on four grids per sign. Compare the principal diagnostics in [trajectory.txt](trajectory.txt) to within $10^{-6}$. The last digits of residuals can depend on the platform. Only the first two programs use exact arithmetic. Neither the formal series up to finite order nor the grid comparisons prove the theorem.

File hashes are in [SHA256SUMS](SHA256SUMS) and can be checked with the following command where available.

    shasum -a 256 -c SHA256SUMS

This is an expert-review task. The reproducibility checks are separate from any evaluation by Physics Commons. The [written problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-6472) asks for selection for a specified class. The restrictions in §1 include spatial homogeneity on each side and a complete regular null passage. This work gives no general law for arbitrary inflationary regions.

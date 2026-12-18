# PC-90328 · Universal labelled vertex-minors in a random graph

Denis Titov · Independent researcher

[Written proof](proof.md) · [Comparison and second proof of the dependence estimate](review.md) · [Development notes](log.md)

For $G(n,1/2)$ the proposed threshold for universality on any prescribed $t$ vertices is $t\sim\sqrt{2n\log_2 3}$. A separated ternary code, a common random core and conditionally independent reserve blocks give the lower side. Symplectic counting gives the converse even for one prescribed matching. This addresses [Conjecture 5.3 of Ascoli et al.](https://arxiv.org/abs/2602.09049v2) and gives $N_{\rm P}(k)\le (2/\log_2 3)k^2+O(k^{3/2})$. The [PC question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90328) about specially designed quasi-linear resources remains open.

Run `python3 -I check.py` in this folder with the standard library and compare [checks.txt](checks.txt). The tests enumerate small inverse pairs, repairs and local-complementation orbits, check block elimination and symmetric completion, and test the parameter budget. They do not prove the asymptotic result. To check the [auxiliary Lean file](Bounds.lean), run `lake env lean /path/to/Bounds.lean` in a Mathlib installation for Lean 4.35.0. [Saved report](lean-report.txt). No official checking program was provided. The full proof and priority require independent review.

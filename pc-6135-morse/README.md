# Pressure derivatives, single wells and free crystals · PC-6135

**Scope and attribution.** We propose a partial result for Morse interactions. In the plane, for $\alpha>\log 8$ the resulting order is triangular. In three dimensions for sufficiently large fixed $\alpha$ it is relaxed HCP. The planar inverse-power family and the pressure-normalized Gaussian comparison have prior work by Sun and Sun–Hu and are included for context and verification.

[Xulei Sun, v1](https://doi.org/10.5281/zenodo.25592138) and [Xulei Sun and Ruiyang Hu, v2](https://doi.org/10.5281/zenodo.25620121) already treat all planar Mie exponent pairs $p>q>2$, including local order. See Theorems 1.2–1.4, the [description of the Gaussian construction](https://github.com/feixukeji/lennard-jones-crystallization/blob/a150616d6f52def189735c6cf5b103e5a0f261b0/anc/lean/STATUS.md#L45-L64) and [the representation code](https://github.com/feixukeji/lennard-jones-crystallization/blob/a150616d6f52def189735c6cf5b103e5a0f261b0/anc/lean/LJ/Gen/Rep.lean#L286-L318). The pressure-normalized Gaussian comparison is already present there. We claim no priority for those results or that method.

A partial result on the [sufficient-family problem](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/). The proof asks for no prescribed density, contact graph, lattice or boundary conditions.

* [Part I](proof.md) gives a planar comparison for one sign change in the Gaussian density at zero lattice pressure. It includes every Mie pair $A r^{-p}-B r^{-q}$ with $A,B>0$ and $p>q>2$, and every Morse well $e^{-2a(r-1)}-2e^{-a(r-1)}$ with $a>\log 8$. Free sequences of sublinear energy excess have triangular order at a typical particle, in the local weak sense modulo orientation.
* [Part II](certificate.md) supplies the computer-assisted lemma for Part I. Two explicit polynomial Gaussians suffice for the whole parameter range. Only the finite inequalities use a program. The extension to infinitely many contacts and the selection of a particle-centered limit are analytic.
* [Part III](space.md) gives a separate proof for three-dimensional Morse at sufficiently large fixed $a$, yielding relaxed HCP. This part has no numerical threshold, and uses no computer-assisted inequality. The three-dimensional 12–6 problem and a classification of generic smooth interactions are outside the results.

## Reproduction

In this directory, with Python 3.9 or later and its standard library, run

```sh
python3 -I -B verify.py
python3 -I -B verify.py --audit
python3 -I -B bounds.py
python3 -I -B crosscheck.py
```

The [first output](checks.txt) and [second output](audit.txt) are independent runs of **one** interval implementation. They must finish with a pass for both families. The [rational tests](bounds.txt) support the scalar estimates. The [different finite construction and layer enumeration](crosscheck.txt) are diagnostics. Last printed digits of floating diagnostics can depend on platform. See [internal checks](review.md), [work log](log.md), [selected technical record](trace.jsonl), and [file hashes](SHA256SUMS). The technical record contains exploratory scripts and failures. Use the files here for reproduction.

The [catalogue package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-006135) specifies a Lean target for the local limit of the planar 12–6 minimizers. This target is included in Part I as mathematics. There is no `Solution.lean` in this submission. Running the official `tests/verifier/check.py .` against this directory returned [invalid, missing file](check_output.txt) without checking the mathematics. No formal result or independent expert verification is claimed.

## Attribution

Denis Titov (independent researcher), with OpenAI Codex. The literature and related submissions are linked in [Part I §7](proof.md#7-scope-and-prior-work) and [Part III §1](space.md#1-statement-and-inputs). In particular the planar proof draws on the OpenAI atomic construction, Colbrook and [#6981](https://github.com/OpenRSI-Foundation/physics-commons/issues/6981), and the spatial proof on Hales and Goel. We do not claim priority for the planar 12–6 instance. Original text and data here are offered under CC BY 4.0 and original code under Apache-2.0.

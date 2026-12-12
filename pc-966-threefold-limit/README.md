# PC-966 | Right-angle limits for all symmetry orders from three onward

**Denis Titov (Independent researcher)** · Proposed full solution of the [public mathematical question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-966) · External review requested

The earlier [issue 660](https://github.com/OpenRSI-Foundation/physics-commons/issues/660) treated four or more tips and left one alternative for three. For a threefold patch the derivative could conceivably degenerate along a regular arc. The new comparison uses the same occupied layers in the boundary potential and in its radial derivative. It bounds the derivative away from zero proportionally to logarithmic depth. Together with a rotation bound above 1/6 along the smooth threefold branch, this removes the alternative. The convergence assertion is subsequential. It does not imply uniqueness of the limiting shape.

## Reading order

1. [Branch theorem](proof.md) gives the common argument, including the previous height barriers and the local angle computation.
2. [New threefold argument](threefold.md) proves the missing outer derivative estimate. Equations (13) through (17) are the key steps.
3. [Scalar integral certificate](integrals.md) explains the two different interval calculations for (17). [Height and speed checks](certificate.md) explains the bounds for the whole smooth family.
4. [Local log](log.md) and [verification transcript](trace.jsonl) document reproducibility. [Official verification status](check_output.txt) distinguishes the public problem from its narrower checker.

## Reproduction

Run from this directory with assertions enabled. Python 3 with numpy 2.3.5 and python-flint 0.8.0 was used locally.

```
python3 speed.py
python3 tangent.py
python3 cross_speed.py
python3 cross_tangent.py
```

The first two check all finite inequalities used in the proof. The last two recompute the new threefold bounds by alternative enclosures. Each program raises an exception on failure. See [recorded outputs](runs.txt). The same author and AI workflow produced these checks, so they provide reproducibility within the project. External validation is still needed.

For the optional [Lean lemmas](Extrema.lean), use the Lean and Mathlib revisions recorded in [lean-check.json](lean-check.json) and run `lake env lean Extrema.lean` from a Mathlib environment. These five local results include the maximum principle on an interval under the stated derivative hypotheses and the sign calculation at a critical width. They do not formalize the layer identities, numerical enclosures, fluid equations or branch theorem.

## Sources

* [Hassainia, Masmoudi and Wheeler](https://arxiv.org/pdf/1712.03085), Theorem 1.1, Conjecture 1.3, Section 5. Global family, symmetry and radial degeneration.
* [Huang, Tong and Zheng](https://arxiv.org/pdf/2608.13134), introduction, Sections 2, 3 and 5. Separate construction for high symmetry, strip formulation and specific inequalities imported in the proof.
* [Wang, Zhang and Zhou](https://arxiv.org/pdf/2306.03498), Theorem 3.2 on regular arcs. The corner calculation here uses a direct second-harmonic argument.
* [D. Titov, prior partial proof and code](https://github.com/DTitovAI/physics-commons-research/tree/013cd2ecee6fd8f598905548bfe294d9a2f7da37/pc-966-rotating-corners). Portions of the text and verification code are incorporated here, with new threefold estimates as identified above.

OpenAI Codex assisted with research, drafting, implementation and local testing. The paper and checks are offered for mathematical scrutiny. No official score, independent verification, or priority ruling is claimed.

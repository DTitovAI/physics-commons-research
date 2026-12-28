# PC-6135 · Smooth perturbations and the stable Morse endpoint

Denis Titov, independent researcher, with OpenAI Codex.

**Partial result on [PC-6135](https://openrsi.foundation/openrsi-physics/commons/p/PC-006135/).** The [planar theorem](proof.md) allows arbitrary sufficiently small radial perturbations in a weighted $C^2$ norm, without a sign restriction on their Gaussian representation. It treats every stable two-power Mie reference and every positive-integral ordered exponential reference in (1). The lattice spacing may move. The [endpoint theorem](endpoint.md) excludes even exceptional periodic local limits at zero integral in dimensions two and three.

For planar Morse with positive core the stable range starts at $\log 8$. The exact boundary has no crystalline limit as defined in the problem. Every larger parameter gives triangular order. The size of the perturbation neighborhood is qualitative. Three-dimensional crystallization throughout the strictly stable regime and a general classification remain open.

## Verification

The planar proof uses the weighted Gaussian comparison and local contact bounds from [#12139](https://github.com/OpenRSI-Foundation/physics-commons/issues/12139). The earlier all-exponent Mie work and Gaussian method of Sun and Sun–Hu are credited with links in [§2](proof.md#2-input-and-choice-of-pressure). For the finite input fetch the [pinned original comparison files](https://github.com/DTitovAI/physics-commons-research/tree/d29b895476a0596bfa20e1282a695118b17a1832/pc-6135-morse) and run there

~~~sh
python3 -IB verify.py
python3 -IB verify.py --audit
python3 -IB bounds.py
python3 -IB crosscheck.py
~~~

Read the analytic extension in Parts I and II of that proof. In this directory run

~~~sh
python3 -IB check.py
~~~

Compare with [checks.txt](checks.txt). The script checks exact identities in the segment calculation on 122 shells, negative controls and the threshold signs. The all-range estimate and the exclusion of unusual centers are analytic. The endpoint proof is independent of all interval calculations. The official [Lean checker](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/tree/main/tasks/PC-006135) targets a different, narrower instance. Running its verifier against this directory gave [missing Solution.lean](check_output.txt). It did not evaluate these written arguments.

[Internal review](review.md) · [Log](log.md) · [Selected technical events](trace.jsonl) · [Hashes](SHA256SUMS). Original text and data under CC BY 4.0 and original code under Apache-2.0.

# PC-1068 · a fixed wave generator with microscopic GOE statistics

**Written partial result.** The operator is $\sqrt{A\Delta/(4\pi)}+\theta K$ on a closed orientable hyperbolic surface, where $K$ is a compact, nonlocal coupling in an ordered real Laplace basis. It preserves geodesic propagation modulo compacts at fixed times. The scalar Laplacian case $\theta=0$ remains open.

The [proof](proof.md) derives the ordered pair limit of the Gaussian orthogonal ensemble at mean-spacing resolution, for every continuous compact test, using one fixed operator and sharp moving windows including $[T,T+T^{3/4})$. A single four-letter array with fixed amplitude and Jacobi rules works on all these surfaces for every fixed real $\theta\ne0$. Sections 6–9 pass from expected local statistics to a simultaneous statement and give a finite-choice specification, without a practical complexity claim. Section 11 gives a separate sharp stability test. References and prior results are in Section 12.

For review start with the two resolvent bounds in §3, the scaling in §4, the replacement cost in §5, and the quantifiers in §9. The [internal review](review.md) details potential failure modes and limits.

## Reproduction

Run `python3 -IB check.py` here with the Python standard library. Compare [internal_output.txt](internal_output.txt). These are exact small tests. The theorem is analytical.

The registered checker accepts only a Lean proof for the unmodified surface. Run `python3 -IB /path/to/PC-001068/tests/verifier/check.py submission` using the [official package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-001068/instruction.md). The [formal scope](submission/scope.md) and [actual output](check_output.txt) give the reason for the negative verdict. The program does not evaluate the written argument.

[Research log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

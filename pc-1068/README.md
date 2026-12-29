# PC-1068 · Same fixed-time propagation modulo compacts, different microscopic pair statistics

**Partial result for [PC-1068](https://openrsi.foundation/openrsi-physics/commons/p/PC-001068/).** On one and the same surface, two wave generators give the same propagation of order-zero observables modulo compact operators at every fixed time. Their squared positive frequencies have different microscopic pair statistics. A nonlocal coupling in the ordered energy basis produces the Gaussian orthogonal ensemble (GOE) pair limit. A comparison generator has squared levels $i+o(1)$. Section 10 separates the limits with one continuous test. This leaves the Bohigas–Giannoni–Schmit conjecture for the unperturbed scalar Laplacian open.

For the hyperbolic case set $H_\theta=\sqrt{A\Delta/(4\pi)}+\theta K$ on a closed orientable surface of curvature $-1$. The spectral argument of Theorem 1 also applies on each fixed flat two-torus, where the geodesic flow is integrable. This isolates the role of the coupling.

The [proof](proof.md) derives the ordered pair limit of the Gaussian orthogonal ensemble at mean-spacing resolution, for every continuous compact test, using one fixed operator and sharp moving windows including $[T,T+T^{3/4})$. A single four-letter array with fixed amplitude and Jacobi rules works on all these surfaces for every fixed real $\theta\ne0$. Sections 6–9 pass from expected local statistics to a simultaneous statement and give a finite-choice specification, without a practical complexity claim. Section 11 gives a separate sharp stability test. References and prior results are in Section 12.

Start with the integrable control in §1 and the test at half a mean spacing in §10. For the GOE limit, check the two resolvent bounds in §3, the scaling in §4, the replacement cost in §5, and the quantifiers in §9. The [internal review](review.md) details potential failure modes and limits.

## Reproduction

Run `python3 -IB check.py` here with the Python standard library. Compare [internal_output.txt](internal_output.txt). These are exact small tests, including the rational inequalities used in §10. The theorem is analytical.

The registered checker accepts only a Lean proof for the unmodified surface. Run `python3 -IB /path/to/PC-001068/tests/verifier/check.py submission` using the [official package](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-tasks/blob/main/tasks/PC-001068/instruction.md). The [formal scope](submission/scope.md) and [actual output](check_output.txt) give the reason for the negative verdict. The program does not evaluate the written argument.

[Research log](log.md) · [Selected technical events](trace.jsonl) · [File checksums](SHA256SUMS).

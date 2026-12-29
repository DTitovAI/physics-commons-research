# Which boundary data determine the spinor mass?

A partial result for [PC-976](https://openrsi.foundation/openrsi-physics/#commons/p/PC-976) following [#13531](https://github.com/OpenRSI-Foundation/physics-commons/issues/13531). The earlier [fixed paper](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md) labels two energy readings by a relative index. Its measurement (5) caps them by the two lowest derivative residuals.

## Results and reading order

1. [The filling theorem](proof.md). Fix the boundary spin structure and the readings are independent of the interior. Forget that structure and even isometric spacetime collars can give masses $\pi$ and $\pi/2$. Formula (U) handles the hidden structure by taking finite extrema over spin-bounding lifts. It preserves positivity under one admissible filling and vanishes for Minkowski boundaries. It equals (5) on every sphere and inherits both limits with the same alignments. It can change the answer on a torus. Direction on higher genus uses supplied axes.
2. [Theorem S](selection.md). Conditional selection of (5) and (U) by an exact-zero test and optimal Lipschitz stability below an explicit signed ceiling. The distance is attained by a finite rank perturbation preserving the adjoint constraint. The model includes nonlocal errors.
3. [Theorem B](boosts.md). On every fixed smooth boundary, normal observers of zero mean rapidity can drive the energy of this measurement to zero. Given a uniform rapidity budget $L$, the order is exactly $e^{-L}$ for an initially positive energy. The proof handles zero modes and works simultaneously over the finite family. Minimizing this measurement over all smooth observers therefore loses information.
4. [Theorem C](comparison.md). A sharp infimum for an explicitly normalized class of spinor pairs on a sphere. At one observer the value of (5) lies strictly below that entire class. The spherical rest value illustrates a calibration lost by (5). The comparison is limited by the exact hypotheses in C2.

The work answers specific objections concerning dependence and selection. It does not establish unique physical preference or priority over the entire Bergqvist family. A canonical momentum direction at higher genus, strong rigidity and physical observer selection remain open here. A specialist check of the sign convention, the separated-support construction and the scope of the comparison is particularly welcome.

## Related work

* [Bergqvist, 1992](https://iopscience.iop.org/article/10.1088/0264-9381/9/8/012) already describes infinitely many candidates. We used the published abstract. [Reall, §3](https://arxiv.org/pdf/2410.11956#page=13) explains the free second equation. These motivate the explicit comparison in C2.
* [Wang and Yau](https://arxiv.org/abs/0804.1174) study admissible embeddings and observers. [A timelike mean curvature proposal](https://arxiv.org/abs/2407.00593) and [a spacetime Bartnik mass result](https://arxiv.org/abs/2606.07781) concern distinct prescriptions. Theorem B is only about the two-level observer measurement. No claim concerns minimizing the Wang–Yau energy or taking a Bartnik extension infimum.
* [Spin fill-in rigidity](https://arxiv.org/abs/2404.17533) and [spinor methods for quasi-local positivity](https://arxiv.org/abs/2401.13909) supply background on spectral boundary conditions. [Weighted Dirac eigenvalues](https://arxiv.org/abs/2508.07591) treats variational comparison. B2–B4 construct a single zero-mean rapidity profile forcing both spectral branches towards zero for any prescribed finite number of levels.
* The proof gives the projection count, bordism and infinity references in place. The constrained distance argument is an application of self-adjoint norm-preserving completion and Lipschitz extension ideas. Compare [norm-preserving dilations](https://doi.org/10.1137/0719029) and [McShane–Whitney extensions](https://lmcs.episciences.org/6105/pdf). Both elementary arguments are included in S2–S3.
* [Bo Chen, #1809](https://github.com/OpenRSI-Foundation/physics-commons/issues/1809) considers scalar-flat extensions with round leaves. [#12352](https://github.com/OpenRSI-Foundation/physics-commons/issues/12352) uses positive inward convergence. Neither is the measurement being minimized in B1.

## Reproduction

The proofs are analytical. The scripts give additional controls. Use Python 3 and NumPy for the last two commands. The reference run used NumPy 2.2.6.

~~~sh
python3 -B -Werror tori.py
python3 -B -Werror readings.py
python3 -B -Werror completion.py
python3 -B -Werror observer_test.py
~~~

[Recorded output](checked.txt) · [Work log](log.md) · [Selected technical records](trace.jsonl). The torus shifts and polynomial identities use rational arithmetic. The decimal display uses a floating-point square root. The matrix completions and the finite Fourier slice are numerical stress tests. They do not certify the continuum theorems. This problem has expert verification and no official checking program.

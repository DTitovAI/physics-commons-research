# Technical record for PC-5586

17 December 2026, UTC. See [selected technical entries](trace.jsonl) for recording times, selected public references, retrospective search topics, mathematical checkpoints, versioned writes, calculations and test outputs. Draft fragments are superseded by the final files. Times on test entries are completion times.

## Literature and scope

The search used the [public problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5586) and the public issue index. The [density-functional survey](https://arxiv.org/abs/1912.10424) and [Seven Useful Questions](https://arxiv.org/abs/2207.05794) give background. [Lewin, Lieb and Seiringer](https://arxiv.org/abs/2203.12473) discuss an exchange-specific bound. The public card's displayed numerical estimate is superseded in a [preprint by Ye Li, v2](https://arxiv.org/abs/2612.19596), which reports a gap below $0.000023$ and a two-electron result. Section IV of that paper motivated the use of positive one-electron densities and a positive quadratic remainder. No priority for those techniques is claimed. The additional search for three-electron and higher-rank cases did not identify the statements here. The search cannot exclude all parallel work.

## Development

- Recast the Coulomb form as a matrix norm. In a spatially discrete frame the exact off-diagonal row sum gives a budget for pair densities. Equal half weights work for classes of mass at least half. Unequal weights make every frame of excess one admissible, even with one very small class. Direct addition of powers fails on overlapping sets. Partitioning into arbitrarily fine sets with the exact local masses and passing to a weak limit resolves this issue.
- For the perturbation error use a deliberately coarse cutoff estimate. The naive diagonal expression using $1-2x$ can fail, so the final proof uses the larger argument in (6).
- For continuous directions optimize a scalar density based on the overlap. The first harmonic condition in complex rank three singles out the cube $10u^3$. Its angular cost before covariance corrections has cube $80/81$ relative to the target. A second design need not make the mass of the scalar density constant. The inverse weight in the Bessel inequality cancels the variable mass by a tangent bound. Recalculation in a traceless block basis gives the degree-two multiplier, checked separately by Gram–Schmidt. A shifted cube works for two real ranks. The complex rank-four obstruction is optimized by a positive-part cube.
- `python3 -B check.py` verifies rational moments, edge costs and the strict obstruction. `python3 -B stress.py` integrates the complex rank-three Gram test on 7744 points and checks ten finite frames up to 50 occupied orbitals. The design gives variable relative mass between about 0.857 and 1.102 on this grid. The anisotropic control raises the Gram maximum to 1.28571429. `Exchange.lean` checks only scalar lemmas. See [README.md](README.md) for commands.

The results require independent mathematical review. Access to the official package was unavailable (HTTP 401).

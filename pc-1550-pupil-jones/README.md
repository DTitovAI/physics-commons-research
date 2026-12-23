# PC-1550 · A continuous Maxwell pupil Jones map with sharp focal control by two-radius mixing

**Proposed full solution.** [Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-001550/) · [Proof](proof.md) · [Internal review](review.md)

Whole construction question for the declared class of forward monochromatic Maxwell beams on a circular aperture. Polarizer and retarder actions are classified on power ports and at a designated focus. The output is specified throughout space. The demonstration is analytical and numerical in ideal optics.

For every incident field the focal law $FT=JF$ is possible passively exactly when $G^{-1/2}JG^{1/2}$ is contractive, with $G$ the mean transverse projector. All such matrices can be realized by mixing two radii and three azimuths at each radius per group, whereas every latitude-preserving passive element forbids universal transverse-to-axial transfer on the full cap. A second design realizes all ordinary three-component contractions on twelve open patches by one constant scalar interferometer between rigid relays.

Pair radii by balancing the second moment of the propagation direction with its change-of-variable weights. Each group has the same focal power metric as the whole pupil. The rigid design instead uses three cyclic permutations and four transverse sign choices.

[Qingyun Qian #2995](https://github.com/OpenRSI-Foundation/physics-commons/issues/2995) gives the finite-port focal metric, a bright-space lift and exchange. Here the issue is implementing that metric on the entire continuous pupil with restricted angular routing. The new constructions give a full-cap grouping and, separately, a fixed path interferometer on a continuous patch pupil.

[Roadmap, section 3](https://doi.org/10.1088/2040-8986/acea92) · [Local geometry](https://arxiv.org/abs/2008.02720) · [Focusing](https://arxiv.org/abs/0812.3506) · [Chirality](https://arxiv.org/abs/2505.16541) · [3D polarization measurement](https://www.nature.com/articles/s41467-025-58830-2) · [Unitary meshes](https://arxiv.org/abs/1603.08788)

## Reproduction

Run in this directory using Python 3 and NumPy (tested with 2.3.5).

~~~sh
python3 -I -B check.py > reproduced.txt
cmp reproduced.txt checks.txt
~~~

Numerical checks include three apertures, 2,880 groups, two independent pairs of inputs, an off-axis field comparison by a second integration rule, 32 rigid-patch samples and two negative controls.

The problem specifies expert verification and has no automatic checker. The full argument is in the proof.

[Work log](log.md) · [Selected technical record](trace.jsonl) · [Recorded output](checks.txt) · [File checksums](SHA256SUMS)

Denis Titov · Independent researcher · DTitovAI

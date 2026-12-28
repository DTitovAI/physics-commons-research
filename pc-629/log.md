# PC-629 · Technical work log

**Revision notice.** The entries before the revision heading document the original investigation. Please use the [revised proof](proof.md) and the correction at the end of this log for the current claims.

27 December 2026. Times in UTC. This is an edited summary of technical milestones. The accompanying selected machine-readable record includes comparison metadata, derivation notes, evolving drafts, commands and outputs. Personal details and local environment identifiers are omitted. It is not a complete session export.

* 11:09. Selected the specified-observable alternative in the 1984 entry. Compared the card, solution list and issue texts. Li's earlier construction translates disjoint slabs. The target here is a velocity imbalance that uniform translation of an isolated system cannot remove.
* 11:10–11:12. Checked [Simon, p. 428](https://math.caltech.edu/SimonPapers/R27.pdf#page=4), [Li, v1.1](https://github.com/hancheng-li/physics-commons-pc-629/blob/c0d1c2c766c7d7f940892cf94d70b141f859bd42/proof.md), the kinetic references on the card and [central-force phase mixing](https://arxiv.org/abs/2005.05988). The scanned historical source was inspected visually. Constructed the harmonic intersite shell and the counterterm. The second derivative of total potential energy permits a scalar equilibrium check by stationarity and a moment contraction. A prepared crystal at rest with no center velocities would constrain the shell coordinates. Added a traveling center wave and full-dimensional perturbations.
* 11:13–11:16. Derived the full-shell variance bounds and the two-frequency change of variables. Let the block energy sums vary subject to a single sum rule. Used conditioning to retain the frequency spread and concentrated independent blocks. Tested the opposite claim of complete thermalization. The low-speed cutoff stays separated at all times. Specified fixed angular windows and added the kinetic fraction.
* 11:17–11:19. Ran `python3 -I -B check.py` and `python3 -I -B crosscheck.py` in the solution directory. The 512-particle force check detected the deliberately omitted term at all six times. Added the large finite illustration and reran the second program. Its horizontal fraction is 0.999919 initially and 0.500523 at time 10000. See [all printed readings](checks.txt). Dimensionless rescaling of the preparatory bumps matches this example.
* 11:18–11:20. Compared with [Moreno, Rioseco and Van Den Bosch](https://arxiv.org/abs/2201.07019) on the inverse-time rate and [Kuzkin and Liazhkov](https://doi.org/10.1103/PhysRevE.102.042219) on directional temperatures. Rechecked the proposal against the public question and prior issue texts. The only matched earlier solution submission by PC identifier was [6399](https://github.com/OpenRSI-Foundation/physics-commons/issues/6399). Its pinned text and the version-tagged proof agreed. The search does not establish absolute priority. See [scope and falsification attempts](review.md).

The catalogue calls for expert review. All arithmetic and trajectory tests in this directory are internal checks.

## Revision of 2026-12-28 UTC

**Revised scope.** Partial result on selected observables in a specially prepared sector. Approach to equilibrium of the general gas and the dominant ergodic component question remain open. See the [review that prompted this revision](https://github.com/OpenRSI-Foundation/physics-commons/issues/10651#issuecomment-8134761758).

### Persistent lattice order

Consider $D=N^{-1}\sum_i\exp(2\pi i q_{i,1}/40)$. The unrestricted microcanonical mean is zero by translation through 20 units in the first coordinate. On the prepared sector, remove the common phase of $\bar Y_1(t)$. From (5), $\sum_{j\sim k}|Y_j-Y_k|^2<1/256$. The periodic square graph has first positive Laplacian eigenvalue $4\sin^2(\pi/m)\ge16/m^2$, by Fourier diagonalization. Thus the root mean square of $Y_j-\bar Y$ over the $m^2$ sites is below $1/64$ for all times. By the triangle inequality in normalized Euclidean norm and the displacement bounds proved here, the rms displacement after removing the common drift is at most $1/8+1/64+1.42$. Using $\cos x\ge1-x^2/2$ on the rotated real part gives
$$
 |D|\ge 1-\tfrac12(2\pi/40)^2(1/8+1/64+1.42)^2>0.96 .
$$
This compares a complex mode with its mean. It does not estimate the equilibrium mean of its modulus.

The original checks were rerun. The prior log and trace record earlier stages. The revised proof and scope supersede any incompatible statements there. The technical selection is incomplete. This revision is summarized in the present log.

### Additional checks on the revision

Checked the residual wave bound using the first nonconstant eigenvalue of the periodic square graph. With the common drift removed, the displacement estimate and the elementary bound pi < 22/7 imply a lower bound greater than 0.9699 for the modulus. Translation symmetry gives a zero mean for the complex mode.

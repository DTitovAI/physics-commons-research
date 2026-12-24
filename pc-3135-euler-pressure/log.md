# Work log

## Scope correction · 2026-12-24T18:11:44Z

**Partial result.** This is an ensemble-specific partial result on the scaling and the limiting two-particle statistics in PC-3135. Random translations and a common Haar rotation give homogeneity and isotropy. The flow is smooth and nonstationary. It does not meet the turbulence requirement. No inertial range or dissipation anomaly is established.

The relevance to PC-3135 is a controlled test of a two-particle statistic and of pressure reconstruction in the same high-dimensional limit. A computation can get the paths right while missing a nonzero part of the pressure variance. This test leaves open the requested turbulent mean-field closure of the active Lagrangian pressure interaction under independently specified forcing.

The full-solution claim is withdrawn. Both mixed pressure terms in (1) cancel in the acceleration against terms in the solution-dependent force. The planar Euler pressure remains active.

The unchanged technical selection documents the original development. This correction and the revised proof, README and review supersede older descriptions of scope. The original program reproduced the archived output exactly. These finite checks do not verify the limiting claims.

## Earlier work

23 December 2026 UTC. Technical summary of the derivation and limits.

1. Compared the ensemble-specific construction request with the pressure problem in the Lagrangian review. A direct product of independent planes had no dense interaction.

2. Added off-diagonal shear coupling. Constant local shear amplitude killed the mixed pressure. A sine amplitude gave a solvable mixed Poisson equation and a transpose contribution.

3. Replaced naive independence of matrix rows along the trajectories by a finite-grid conditioning proof with independent regularization of each column. Used volume preservation twice, for clipping bounds and for the transpose regression.

4. Added a transported velocity with no force. Identified the lowest time order at which a frequency can involve a specified number of cells. Checked the pressure projection and transfer in finite arrays.

5. Tested multiple initial scale groups to distinguish actual forward transfer from direct work by the force. Checked the absence of mixed resonant triads and the initial transfer across twelve cuts.

The included trace is a partial record. Technical file times are UTC modification times. The program invocation and its output are recorded at verification. Source listings were checked again before packaging.

# Work log

23 December 2026 UTC. Technical summary of the derivation and limits.

1. Compared the ensemble-specific construction request with the pressure problem in the Lagrangian review. A direct product of independent planes had no dense interaction.

2. Added off-diagonal shear coupling. Constant local shear amplitude killed the mixed pressure. A sine amplitude gave a solvable mixed Poisson equation and a transpose contribution.

3. Replaced naive independence of matrix rows along the trajectories by a finite-grid conditioning proof with independent regularization of each column. Used volume preservation twice, for clipping bounds and for the transpose regression.

4. Added a transported velocity with no force. Identified the lowest time order at which a frequency can involve a specified number of cells. Checked the pressure projection and transfer in finite arrays.

5. Tested multiple initial scale groups to distinguish actual forward transfer from direct work by the force. Checked the absence of mixed resonant triads and the initial transfer across twelve cuts.

The included trace is a partial record. Technical file times are UTC modification times. The program invocation and its output are recorded at verification. Source listings were checked again before packaging.

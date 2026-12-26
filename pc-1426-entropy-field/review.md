# Internal review · PC-1426

| Potential failure | Check |
|---|---|
| Compare different plant actuators | The two normalized couplings, rates, drive direction and bound are shared. The coherent arm returns the field by scattering. The measured arm retains a record and the second port has fresh vacuum. The model excludes direct joint Hamiltonians and white-noise drive on the plant. |
| Ignore correlations with the scattering controller | All joint observables with plant Pauli $Y$ close homogeneously. Test the signs of the cascade Hamiltonian and dissipator without replacing the scattering matrix by a scalar. |
| Optimize conditional entropy | The norm that enters the entropy is that of the ensemble mean. The expected squared conditional norm is used only to control the available torque. Complex homodyne phases and complex displacements are included. |
| Advantage from singular instantaneous feedback | A bounded angular speed acts on the plant throughout. Dividing by the measured coordinate at zero would be illegitimate. Two balanced counting channels give a finite initialization, followed by a displaced detector bounded separately for each setting. The preparation penalty vanishes in the indicated limit. |
| Degenerate cases | At zero drive the measured state stays unpolarized on average. The coherent construction still pumps it. The output argument works even when intrinsic depolarization is zero. The entropy expansion fixes the drive bound before taking short times. |
| Metric depends on chosen dilation | The metric is explicitly on the time-labelled physical joint rays. Even the optimum phase emits with strictly positive initial intensity. Projecting onto each future vacuum slice supplies a lower bound on the length without an assumption about a speed operator. Different environmental identifications or control costs may give different geometries. |

The [code](check.py) uses direct complex matrix operations for the drift identities. The count sign and squared radius tests and the entropy interval are rational. A finite collection of tests cannot replace the policy-uniform bounds in the proof. The result does not claim the exact measured optimum at general finite times.

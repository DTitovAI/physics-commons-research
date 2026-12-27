# Internal review · PC-1426

**Partial result for one asymmetric feedback budget.** The coherent connection transmits the noisy field itself. The measured circuit has a fresh vacuum at the second port and can act on the plant only through a drive with a fixed pointwise cap. The bounds depend on this restriction. A finite-length geometric explanation of their size remains open.

| Potential failure | Check |
|---|---|
| Compare different plant actuators | The two normalized couplings, rates, drive direction and bound are shared. The coherent arm returns the field by scattering. The measured arm retains a record and the second port has fresh vacuum. The model excludes direct joint Hamiltonians and white-noise drive on the plant. |
| Ignore correlations with the scattering controller | All joint observables with plant Pauli $Y$ close homogeneously. Test the signs of the cascade Hamiltonian and dissipator without replacing the scattering matrix by a scalar. |
| Optimize conditional entropy | The norm that enters the entropy is that of the ensemble mean. The expected squared conditional norm is used only to control the available torque. Complex homodyne phases and complex displacements are included. |
| Change the drive budget | [Schuture’s current-feedback example](https://github.com/OpenRSI-Foundation/physics-commons/issues/8999#issuecomment-8102870584) gives $s(\bar x_1)-s(C)$ near $0.008428$ and $s(\bar x_2)-s(C)$ near $-0.05346$ at the stated test point. The updated §5 includes the Itô cross term and rational enclosures. The formula for the gap at fixed $U$ cannot be extrapolated to an ideal current drive. |
| Degenerate cases | At zero drive the measured state stays unpolarized on average. The coherent construction still pumps it. The output argument works even when intrinsic depolarization is zero. The entropy expansion fixes the drive bound before taking short times. |
| Metric depends on chosen dilation | The metric is explicitly on the time-labelled physical joint rays. Even the optimum phase emits with strictly positive initial intensity. Projecting onto each future vacuum slice supplies a lower bound on the length without an assumption about a speed operator. This generic emission effect gives no quantitative entropy comparison. A finite-length explanation remains open. |

The [code](check.py) uses direct complex matrix operations for the drift identities. The count sign and squared radius tests and the entropy interval are rational. A finite collection of tests cannot replace the policy-uniform bounds in the proof. The result does not claim the exact measured optimum at general finite times.

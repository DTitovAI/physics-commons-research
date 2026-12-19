# Scope, attribution and internal review

The [original problem](https://github.com/OpenRSI-Foundation/physics-commons/issues/3419) concerns the entire Lipschitz ball with the fixed first segment and endpoint. Its [technical note](https://github.com/DelicateNorman/crack-history-shielding/blob/21ef5a69a8f0253679fc417ed7301d65658fbce8/proof.md) supplies the leading release reduction. I use this and the variational formula in [issue 3573](https://github.com/OpenRSI-Foundation/physics-commons/issues/3573). That calculation excludes deficits at least $7/24$ after angular reflection. My comparison addresses small positive deficits, including paths converging uniformly to the tent with slope errors of magnitude two. There may be a gap of intermediate deficits. My numerical reference enclosure concerns $D$, before multiplication by $\pi/2$.

The public card's additional references were checked at abstract level for context, covering [curved paths](https://arxiv.org/abs/2502.16508), [antiplane crack-defect interaction](https://arxiv.org/abs/1501.01815) and [conformal capacity](https://arxiv.org/abs/2205.08107). No theorem from these papers is needed for the new comparison. The comparison of priority is limited to the material located.

## Attempts to falsify the comparison

* The pointwise sign need not persist near the far endpoints of a lip. The certificate compares a positive initial integral with the whole adverse integral. The proof uses only intervals touching the peak.
* A double turn can shrink into the vertex without any small slope difference. Weak convergence at fixed scale alone misses this. Section 3 rescales the smaller intervals and Section 4 keeps the entire possible adverse contribution from the shortest layers.
* At fixed midpoint one displaced peak may have an arbitrarily smaller error than the other. The local small parameter is the error on that half. The containing and contained sectors only require the envelope on the other half. Replacing both errors by the larger one in the absorption step would leave a gap.
* The corner and its opposite lip have angles $3\pi/2$ and $\pi/2$. Their squared flux masses have orders $r^{1/3}$ and $r^3$ for the reference tent. The density uses projected horizontal distance. Mistaking this for arclength changes the normalization.
* For the reference value, the straight current subtraction removes both divergent corner terms. The new interval is contained in the enclosure from issue 3573. This agreement alone would not establish the signed inequalities.
* The calculation needs positive gaps and an enclosed root. The verifier uses relative coordinates and an analytic second derivative bound, and no uniqueness assertion for the auxiliary nonlinear system.

The proof is computer-assisted. Neither the limiting stress argument nor the endpoint comparison has been certified in a proof assistant.

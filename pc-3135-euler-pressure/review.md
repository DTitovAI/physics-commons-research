# Scope, prior work and internal review

## Relation to the problem

The question near equation (205) of [Falkovich, Gawędzki and Vergassola](https://arxiv.org/pdf/cond-mat/0105199) motivates the [posted problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-3135). This is an ensemble-specific partial result on the scaling and the limiting two-particle statistics in PC-3135. Random translations and a common Haar rotation give homogeneity and isotropy. The flow is smooth and nonstationary. It does not meet the turbulence requirement. No inertial range or dissipation anomaly is established.

The relevance to PC-3135 is a controlled test of a two-particle statistic and of pressure reconstruction in the same high-dimensional limit. A computation can get the paths right while missing a nonzero part of the pressure variance. This test leaves open the requested turbulent mean-field closure of the active Lagrangian pressure interaction under independently specified forcing.

The forcing is built from the solution. Section 2 shows that the whole mixed gradient cancels. A method that retains the planar dynamics and shear but leaves out the returning term in the pressure could reproduce the pair separation and still fail the positive variance test in Section 3. That distinction is what the benchmark tests. Positive nonlinear transfer across finitely many cuts and zero work by the force on each band do not imply an inertial range. The time of positive transfer may depend on the chosen cuts.

[Large-d perturbative renormalization](https://arxiv.org/abs/0809.1289) concerns stochastic Navier–Stokes diagrams. [Numerical work on varying the dimension](https://arxiv.org/abs/2512.00449) studies a different route. The tools for the random matrix part have antecedents in theory of disordered systems, including [Faugeras and MacLaurin](https://arxiv.org/abs/1407.2457) and [Yang on recurrent Gaussian networks](https://arxiv.org/abs/1910.12478). The finite-query conditioning argument is included here. The proposed contribution is the specific Euler embedding, joint diagnostic pressure statistics and transfer test. No claim of inventing Gaussian mean-field techniques or establishing historical priority is intended.

## Tests against overstatement

1. Taking independent planar copies would miss the dense interaction. Taking $a$ constant would remove the entire mixed pressure. The chosen $a$ gives a nonzero $b$ and the two mixed norms in Section 3.
2. The force $f=\gamma(W+\nabla B_*)$ is defined from the solution itself. Both the forward and transpose mixed terms cancel in $f_i-\nabla_iP=-\nabla p_i+\gamma W_i$. Only the planar pressure remains explicit in this equation. The norm identity for the complete force and gradient follows from solenoidality. It does not establish independent mixed-pressure feedback.

3. The one-time uniformity of a tag does not make the whole Gaussian row history independent. The proof conditions on all past actions, then uses conditional uniformity of the limiting local trajectory to evaluate the returning action. A non-area-preserving grid integrator need not have this property.
4. A finite number of selected Fourier modes cannot give a proof of the mean-field limit. The supplied Fourier test reconstructs pressure independently by projecting the complete advective acceleration at time zero and checks the norms and transfer coefficients. The chosen finite matrices in this test have fixed signs and prescribed entry magnitudes. The probabilistic limit uses independent Gaussian entries as in the proof. A separate test sums all initial triad interactions with twelve scale groups to check Section 8.
5. The cap on the Gaussian input must be taken to infinity after mesh refinement. A bound with only a fixed polynomial tail need not overcome the Gronwall cost. The exact single-tag uniform marginal supplies a Gaussian tail here.

The catalogue and open and closed solution texts were searched by task number and nearby terms. No earlier submission for the same task was identified. This is an internal mathematical check. An expert assessment of the restricted limiting law and the continuum conditioning argument is still needed.

# Prior work, internal tests and limits

## What is added

The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-11202) asks for autonomous large-d statistics with all leading contributions. The short-time and renormalized expansions of [Fournier, Frisch and Rose](https://doi.org/10.1088/0305-4470/11/1/020) are important prior work on surviving triads and fixed-order limits (comparison here based on the abstract and the problem description). The angular simplification for independent momenta is explicit in [Adzhemyan et al., discussion following equation (4.9)](https://arxiv.org/pdf/0809.1289). The distinction from mixed momenta there is essential. Our time unit corresponds to fixed variance per velocity component and fixed finite forcing radii. One cannot interchange total-energy and per-component conventions without changing time units.

The [2025 review](https://doi.org/10.1007/s40766-025-00064-5) and the [paper on a possible perturbative RG obstruction](https://arxiv.org/abs/2610.01507) concern field-theoretic expansions. The expansion in the present result is in the advective coupling for finite-band stirring, with positive viscosity at the coefficient step. Continuing the resulting scalar system in that coupling asserts nothing about continuation in a forcing exponent or the validity of a renormalization-group fixed point. The catalogue and open and closed submission texts gave no earlier solution on this task in the checked records. The literature comparison is limited and does not establish priority.

The proposed addition is the induction for a forest of phase observations, the two distinct shared-history terms, the resulting scalar equations and their stationary consequences. The proof avoids a Gaussian approximation to the original velocity. It introduces independent scalar stirring only after the fixed-order Gram comparison with a projected auxiliary system.

## Independent calculation

The direct part of the test code integrates the stationary moment equations backwards in generator order. A state is a list of live velocity legs. A vertex splits one leg, a noise contraction removes two legs, and heat evolution contributes the reciprocal of the sum of live squared momenta. For positive lag take a Laplace transform in that lag, adding the transform parameter to each denominator before reaching the earlier observation. At that boundary one adds the earlier leg. For a response, keep a marked derivative leg, allow either child to carry it, forbid noise pairing on the marked leg, and remove it against a prescribed impulse at the boundary. Conservation of Fourier momentum reconstructs the vector on each edge from the leaves. Tests are propagated in the other direction using both advection and pressure projections. No equation for the particle separation enters this computation.

The other part expands (S) using exact integrals of exponential polynomials. The two parts use rational arithmetic. For unit viscosity, the first test uses unit stirring radius and unit probe radius. The second uses radii 1 and 2 with weights 1/3 and 2/3 and a probe of radius 3. In both, equal-time shell weights, a Laplace transform of the lagged correlation and of the response at parameter 1, and energy balance are compared through fourth order. Parameter 3 is an additional test through fourth order for one shell and second order for two shells.

In particular the one-shell trace weights of order two are $-1/16,1/32$ at squared radii $1,2$. At fourth order they are $23/1152,-11/576,7/1152$ at $1,2,3$. The weighted sum with squared radius vanishes in each order. The two-shell calculation checks changes of radius at vertices. These are finite checks of the coefficient formulas, with no automatic verifier for the research question.

## Failure modes

- Projection onto a fixed transverse component is justified for the averaged trees. Treating transported values on two branches as independent copies of the scalar field would lose their paired noise. Treating two points on the same path as separate terminal particles would use the wrong splitting time.
- The Gram argument uses finitely many independent momenta. At orders comparable to dimension, their Gram matrix can even be singular. The inverse-moment bound for the remote past is explicitly order dependent.
- The small positive viscosity slope in (5) is decisive. In the inviscid limit the linearized integral operator has eigenvalue one. A uniform strict contraction cannot be inferred by continuity from the positive-viscosity calculation.
- Matching an analytic limiting series does not control terms invisible at every fixed order of a finite-dimensional expansion. The missing step is a uniform reconstruction or a nonperturbative identification of all limits of the actual forced systems, including the required response, at fixed coupling. The model's inviscid cumulative spectral tail cannot be inferred for those systems from coefficientwise convergence alone.

For these reasons the result is submitted as partial.

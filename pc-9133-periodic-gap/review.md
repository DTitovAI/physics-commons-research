# Scope and adversarial checks

## What the result covers

The question in [PC-9133](https://openrsi.foundation/openrsi-physics/commons/p/PC-009133/) requires a holomorphic profile with periodic weighted modulus on the full disk. Theorem (1) compares each such profile with the unrestricted polynomial infimum for each sufficiently large observation disk. Taking the lower limit gives a strict gap from the unrestricted density, including when the profile is optimally scaled. Section 7 permits the group, the scale and the profile to change with the observation radius if the quotient diameters have a common upper bound.

The underlying [Problem 6.3.2](https://arxiv.org/abs/1602.03358) contains additional questions. No explicit value for the infimum, full classification of attaining sequences, or exclusion of all zero sets with periodic locations but a nonperiodic modulus is proposed. The special comparison with the regular tessellation uses the identification of its cell value in [Hedenmalm, §3.2](https://arxiv.org/abs/2611.09697). The main comparison does not use that identification.

## Attempts to invalidate the argument

1. **Weight and phase.** A Euclidean variation sees one factor of $\delta$ in its quadratic cost, but none in its linear pairing. Compute the pullback separately: the area contributes $|\gamma'|^2$, the residual contributes $\chi|\gamma'|/\gamma'$, and the conjugated form contributes $\bar\chi(1-a\bar z)\bar p/\overline{\gamma'}$. Their product is the factor in (6). Removing the phase changes the pairing for generic inputs. The finite test explicitly tries this faulty variant.
2. **Boundary divergence.** A bare Jacobian would give the square of a singular kernel with a logarithmically divergent integral at the boundary. The factor in (5) leaves a first power. The integral over any set of area $v$ is then $O(\sqrt v)$ uniformly in the location of the pole. It is valid to require only one fixed inner disk, arbitrarily close to the full disk, for a positive margin in (7).
3. **One local gain is insufficient.** Even an order-one improvement of the unnormalized cost disappears after division by $L_r$. The smaller sector in §4 has unbounded logarithmic mass and the missing inner and outer margins cost only a bounded mass. A covering in the inverse orbit counts the gains while bounded overlap in the forward orbit controls all cross terms. The two centers need not have the same angle.
4. **Concentration and stabilizers.** A sequence of groups need not have a common injectivity radius. Section 7 counts elements, including multiplicity. The number moving the origin by at most one occurs in both estimates. Dividing by this same integer controls the quadratic cost without shrinking the normalized gain. The proof uses a compact family of normalized profiles on ordinary compact subdisks. Zeros are harmless for the almost-everywhere continuity of the sign, since local limits cannot vanish identically in this family.
5. **Admissibility.** Neither a common Taylor degree nor bounded behavior at the unit circle is needed. The expression is evaluated on a closed disk strictly inside the domain of each analytic competitor before approximation. The comparison uses the interior discrepancy. No exterior penalty is estimated.

## Attribution

The direction of the fixed-profile conclusion was already suggested by the observation attributed to Oleg Ivrii on [p. 17](https://arxiv.org/pdf/2611.09697#page=17). The communicated argument itself was not available in that passage. The scope of the present proof, including the uniformity claim, should be assessed with this prior observation in mind. No priority claim is made. The numerical checks in check.py test identities, not the compactness or infinite-orbit argument.

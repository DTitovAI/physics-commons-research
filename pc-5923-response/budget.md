# PC-5923 · What fraction of the mean external power can go into the self field?

An analytical comparison with the open, periodically driven slab in [the fixed manuscript, §§2, 6–7](https://github.com/DTitovAI/physics-commons-research/blob/bd895096db93fba9b58a1c6a3ecfeab25a09ca35/pc-5923/proof.md). The calculation uses (2), (4), (5) and (15). It is independent of the sign correction in (19).

Let $\langle\cdot\rangle$ denote normalized spatial averaging, with a bar for stationary histories and uniform cycle phase. Define

$$
\Delta=\overline K_f-K_M,\qquad Q=-\overline{\langle jE\rangle}=2r\overline W,
\qquad P_{\rm in}=r\Delta+Q,\qquad W=\langle E^2\rangle/(2\kappa).
$$

Here $Q$ is the magnitude of the mean net work of the self field on the particles. Under the assumptions of the submitted model, for positive input,

$$
0\le \frac{Q}{P_{\rm in}}\le\frac{2\kappa}{r^2+2\kappa}<\frac1{21}.
$$

**1. Remove the thermal energy before estimating the current.** For each stationary history the distribution is a mixture over ages since replacement and angular rotation paths. Conditional on the common history the force is a prescribed field. Each transported injection density has the entropy of the spatially uniform Maxwellian $M$ by volume preservation, including the rotations. Concavity yields $S(f)\ge S(M)$ with spatial measure $dx/L$. Let $b=j/n$ be the local longitudinal drift where $n>0$, and zero elsewhere. Relative entropy against the normalized density $M(v-b(x)e)$ gives

$$
0\le D_{\rm KL}(f\Vert M(\cdot-be))
=S(M)-S(f)+\frac{K_f-K_M-\frac12\langle j^2/n\rangle}{\sigma^2}.
$$

Thus $\overline{\langle j^2/n\rangle}\le 2\Delta$. The same inequality follows from the internal energy estimate before (19). The stationary envelopes ensure integrability, with $j^2/n\le\int u^2 f\,dv$.

**2. Retain the density in the field factor.** For this periodic longitudinal field Gauss's law yields the exact identity

$$
\langle nE^2\rangle=\langle E^2\rangle
+\frac{\langle\partial_x E^3\rangle}{3\kappa}
=\langle E^2\rangle .
$$

The weak chain rule applies to the spatially Lipschitz field. Weighted Cauchy–Schwarz over space, histories and phase now gives

$$
 Q^2\le\overline{\langle j^2/n\rangle}\ \overline{\langle nE^2\rangle}
 \le 2\Delta\cdot 2\kappa\overline W
 =2\Delta\kappa Q/r.
$$

If $Q=0$ the bound holds directly. Otherwise $Q\le 2\kappa\Delta/r$. Rearranging with (15) gives the stated power fraction. The endpoint $P_{\rm in}=0$ is excluded from the ratio. No division by $\Delta$ is needed.

**3. Size and scope.** Equation (5) implies $r^2>4[\kappa(2+8D)+A\ell]\ge40\kappa$ since $D\ge1$. At the §7 parameters $L=640,\lambda=1/20,r=1$, one has $\kappa=\lambda/L=1/12800$, hence $Q/P_{\rm in}\le 1/6401$ (below $0.016\%$). This is an upper bound on one stationary energy transfer. It gives no estimate of the instantaneous field relative to the imposed field, of pointwise acceleration, or of the effect of deleting the field on rare tails. We do not claim optimality for $1/21$. The cancellation uses one spatial direction and a periodic electrostatic field. It does not transfer automatically to other geometries or to a closed plasma. 

## Checks

The density factor is essential. Moving the supremum of $n$ outside the field integral introduces an unnecessary $D$. Dropping $K_M$ from the drift estimate loses the uniform fraction as the drive weakens. The damping factor in the field energy balance is $2r$, while the kinetic excess is drained at $r$. The ratio $Q/(r\Delta)$, when defined, has bound $2\kappa/r^2$, which uses a different denominator. [Exact controls](check.py) cover arithmetic and the Fourier identity. The proof is the chain of inequalities above.

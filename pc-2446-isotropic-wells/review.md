# Internal checks of the two examples

The proposed answer concerns the quantifier “all” for positive energy profiles in the problem. It needs one admissible example. It would not answer a question restricted to decreasing energy distributions. The large narrow peak is intentional.

| Possible failure | Check in proof.md |
|---|---|
| The dense core is hollow in energy. | Only the intermediate configuration is. Section 5 adds a strictly positive tail below the final cutoff. All moments come from this same isotropic distribution, with no spatial switch. |
| A large interior ratio does not force a small surface. | Section 3 bounds the potential **and** mass at a common radius. The lapse comparison controls the whole remaining distance to the surface. |
| A coordinate horizon could intervene. | The cell bounds are uniform. Beyond the cells the mass ratio decreases up to the surface and then in vacuum. A compact regular interval persists for the perturbed solution. |
| Extrema in vacuum are irrelevant. | Test values strictly below the new energy threshold force positive local density. The two allowed witnesses at the lower cutoff are separated by a forbidden radius. At the higher cutoff an entire interval containing both critical points is allowed. |
| The mass and asymptotic normalization both change. | Section 5 keeps lengths in the original mass unit and compares unnormalized potentials with the unnormalized cutoff. The perturbed asymptotic lapse cancels. |
| A tiny margin is a rounding artifact. | All test radii and squared values are rational. The smaller comparison near the maximum is checked by exact fractions. No numerical value of the added tail amplitude is inferred. Existence uses strict inequalities and continuous dependence. |
| One could lose regularity near a circular orbit. | The test is on the effective potential itself. The two simple zeros of its derivative persist by local sign and curvature bounds, with no use of a period integral. |

## Second computation

In addition to the proof's recurrence the last function of check.py uses $q=\ell^2$ and unnormalized volume sums, a mesh of step $1/16384$ and scale $10^{18}$. For $q<(1-\epsilon)^2$ the density bounds in the units of the proof are
$$
 D_{\rm lo}(q)=\frac{25(1-\epsilon)^2}{64q^2}\sqrt{\frac{(1-\epsilon)^2-q}{3/8}},\qquad
 D_{\rm hi}(q)=\frac{25}{64q^2}\sqrt{\frac{1-q}{3/8}} .
$$
Use $(\log q)'=(A+W)/(1-2zA)$ in $z$. Let $L,U$ enclose the old $q$. Over the cell $[z,Z]$ an upper increment bound for $\log q$ is $a=(Z-z)(A_{\rm hi}+(1-L)D_{\rm hi}(L))/(1-2ZA_{\rm hi})$ using the old upper mass average. Then $U_{\rm new}=\mathrm{roundUp}(U/(1-a))$ is valid by $e^a\le(1-a)^{-1}$ for $0\le a<1$. The check keeps this below $(1-\epsilon)^2$. Add the corresponding volume increment with density bounds at $U_{\rm new}$ and $L$. The new lower average $A_{\rm lo}$ is a lower bound throughout that cell. For
$$
 b=(Z-z)\frac{A_{\rm lo}+(1-U_{\rm new}/(1-\epsilon)^2)D_{\rm lo}(U_{\rm new})}{1-2zA_{\rm lo}}
$$
use $L_{\rm new}=\mathrm{roundDown}(L(1+b))$. Both exponential inequalities go outwards. This check gives an upper ratio below 0.34462 on the integration interval and a surface lower bound above 0.33670. It shares the static equations with the first computation and is an internal cross-check. Neither program verifies the perturbation theorem.

No assertion of a sharp universal compactness threshold or of priority is made. No expert verdict is implied.

# Two scales of localization

Let $W$ be the screened potential in [the theorem](proof.md), including the chemical potential. Put $T_h=-h^2\Delta/2$ and include two spin states. We prove a lower bound for $h^3\operatorname{Tr}[T_h+W]_-$ and construct matching trial matrices. Write
\[
 \mathcal C(W)=\tfrac12\sum_j Z_j^2+
       \int_\Sigma S(-W_1,-W_2)\,dA,
\]
where $W_i$ are the two traces. Fix a large number $R$ independent of $h$. All estimates hold uniformly under an added constant $o(1)$ in $W$. We prove
\[
\begin{split}
 h^3\operatorname{Tr}[T_h+W]_- &\ge \int p(W)+h\mathcal C(W)-e_R(h),\\
 h^3\operatorname{Tr}((T_h+W)\gamma)&\le\int p(W)+h\mathcal C(W)+e_R(h),\\
 \|h^3\rho_\gamma-n(W)\|_{L^1}+
 \|h^3\rho_\gamma-n(W)\|_{L^{6/5}}&\le C_R h^{5/6},
 \qquad 0\le\gamma\le1,\\
 \lim_{R\to\infty}\limsup_{h\to0}e_R(h)/h&=0 .
\end{split}                                                     \tag{1}
\]
Trial matrices can be supported inside a common bounded set. The signs $p,n,S$ are those of [the plane calculation](interface.md).

## Partition and ordinary boxes

Use a smooth square partition $\sum \phi^2=1$ of bounded multiplicity. Near each centre take one radial cutoff $\chi((x-x_j)/(Rh^2))$ equal to one for radius at most $Rh^2$ and zero beyond $2Rh^2$. Choose a smooth square complement by using cosine and sine of a common smooth angle. The surface layer has balls of scale $\ell=Rh$ centred on the interfaces. Away from these cores and layers take dyadic shells with $r$ comparable to distance to the centre or the interface, up to fixed scales. Cover each such shell by balls of radius a small fixed fraction of $r$, with supports away from the singular set. There are $O(1)$ balls per centre shell and $O(r^{-2})$ per surface shell. Cutoffs on scale $r$ have derivatives of order $k$ bounded by $C_k r^{-k}$.

For example use separated nets, smooth bumps equal to one on smaller covering balls, and divide by the square root of the summed squares. In the layer take an $\ell$-net on the surface with bumps covering also points at distance $\le2\ell$, then start the regular balls at distance $\ell$. At the centres multiply the remaining partition by the square complement. The shell counts follow from the bounded area and bounded local slopes of finitely many Lipschitz graphs. Use fixed smooth cutoffs in the remaining bounded region, and one exterior cutoff where $W$ is uniformly positive. Radii in overlapping supports are comparable. All gradient errors for the exterior are supported in a fixed bounded region.

Locally minimize $h^3\operatorname{Tr}((T_h+W)\phi\gamma_\phi\phi)$ over positive contractions. For the global upper bound add the localized trials, since $\sum\phi\gamma_\phi\phi\le1$. For the lower bound the partition identity for the kinetic form permits subtracting $C h^2/r^2$ from $W$ on each scale, then taking the sum of local infima. Indeed $\sum|\nabla\phi|^2\le C\sum r^{-2}\phi^2$ by overlap and comparability. On the exterior use a uniform $O(h^2)$ shift. The exterior contributes zero to both estimates. The localized variational infimum is the signed negative trace of $\phi(T_h+W)\phi$ times $h^3$, by the variational principle on the form core. One may use finite-rank contractions for taking infima.

In ordinary balls use [Solovej and Spitzer, Corollary 15, (51)–(55)](https://arxiv.org/abs/math-ph/0208044) with semiclassical parameter $h/\sqrt2$ and doubled traces. The scale $f$ is $r^{-1/2}$ near a centre and one near a surface or in the remaining bulk. We have $|\partial^\alpha W|\le C f^2 r^{-|\alpha|}$ through order three. The shift is constant within the local calculation and $h/(fr)\le C$. The errors from the local theorem for either trace bound and for the normalized trial density before multiplication by $\phi^2$ are respectively
\[
 C h^{6/5} f^{19/5}r^{9/5},
 \qquad C h^{9/10} f^{21/10} r^{-9/10}.
\]
The shift costs at most $C h^2 r f^3$ in the phase integral per ball by differentiation. Thus near a centre the two trace errors summed over a shell cost at most
$C(h^{6/5}r^{-1/10}+h^2r^{-1/2})$. Near a surface the corresponding cost is $C(h^{6/5}r^{-1/5}+h^2/r)$. Their dyadic sums are bounded by $Ch(R^{-1/10}+R^{-1/5}+R^{-1/2}+R^{-1})+O(h^{6/5})$.

The pointwise density errors near a centre are bounded by $C h^{9/10} r^{-39/20}$ over shell volume $O(r^3)$, and those near a surface by $C h^{9/10}r^{-9/10}$ over volume $O(r)$. Both sum in $L^1$ to $O(h^{9/10})$. In $L^{6/5}$ the worst surface factor is $h^{9/10}(Rh)^{-1/15}$, giving the stated power.

## Point cores

Rescale $x=x_j+h^2y$. In a core the normalized trace has an overall factor $h$ and the operator inside becomes
\[
 -\Delta_y/2 + h^2 W(x_j+h^2y)
\]
with cutoff $\chi(y/R)$. For fixed $R$ its potential converges in $L^{5/2}(B_{2R})$ to $-Z_j/|y|$, by domination. The phase integral has the identical scaling. The lower partition shift inside the rescaled core is at most $C/R^2$.

For precision, if $\Gamma=\chi\gamma\chi$ has nonpositive rescaled local energy, the kinetic Lieb–Thirring inequality and Hölder give
$\int \rho_\Gamma^{5/3}\le C\int_{B_{2R}} |[V]_-|^{5/2}\le C R^{1/2}$
for the rescaled potential $V$ including possible shift. This implies $\operatorname{Tr}\Gamma\le C R^{3/2}$. The trivial zero trial is allowed. Comparing infima by such trials gives continuity under the stated $L^{5/2}$ convergence for each fixed $R$, and error at most $C R^{-1/2}$ from the shift. In original normalized density units these trials have mass $O_R(h^3)$ and $L^{6/5}$ norm $O_R(h^2)$, since the density is $h^{-3}\rho_\Gamma(y)$ on the $h^2$ scale. The same bounds hold for the core part of $n(W)$.

To evaluate the remaining universal local defect, apply this same partition to the whole-space model $-h^2\Delta/2-Z/|x|+1$ with the identical radial core cutoff and no interface. The ordinary balls have just been estimated without using a core coefficient. The core's unshifted defect divided by $h$ therefore differs, as $h\to0$, from the whole model's normalized defect divided by $h$ by at most $C(R^{-1/10}+R^{-1/2})$ in limsup. This is a two-sided comparison using both localized variational bounds. For the model the exact trace is
\[
  2h^3\sum_{1\le m<Z/(\sqrt2 h)}
           \left(m^2-\frac{Z^2}{2h^2}\right).
\]
The phase integral replaces the sum by the integral starting at zero, by radial integration. The sum of squares formula gives their difference $hZ^2/2+O_Z(h^2)$. Equivalently see the computation following Lemma 17 of Solovej and Spitzer with rescaled kinetic coefficient. The model at $Z=0$ has zero defect. This comparison includes sub-Coulomb centres with zero Coulomb coefficient. The matching uses $h\to0$ first.

## Surface balls

In each layer ball replace $W$ by the two constants at a nearby surface point separated by its tangent plane. Denote this step by $V_i$ and the cutoff by $\phi_i$. For a $C^1$ boundary the mean potential error in $L^{5/2}$ tends uniformly to zero. For Lipschitz boundaries the following averaged estimates suffice:
\[
 \sum_i\ell^2
 \left(\ell^{-3}\int_{\operatorname{supp}\phi_i}|W-V_i|^{5/2}\right)^{2/5}=o(1),
 \qquad
 \sum_i S_i\int_{\mathrm{plane}_i}\phi_i^2
       =\int_\Sigma S(-W_1,-W_2)\,dA+o(1).                        \tag{2}
\]
Here $S_i$ uses the two frozen traces. To see this, use fixed Lipschitz graph charts with smaller subcharts covering the compact interface. In each chart, at almost every base point the graph is differentiable and its area Jacobian has that point as a Lebesgue point. The supremum of the graph's deviation from its tangent over a base ball of radius $C'\ell$, divided by $\ell$, and the mean absolute deviation of its Jacobian there both tend to zero. They are bounded, hence tend to zero in integral over the smaller charts. For each net centre choose a point of differentiability in the projected $\ell$-neighbourhood where the sum of these errors is at most twice its neighbourhood average, taking $C'$ large enough to include the whole support. These neighbourhoods have bounded overlap within each chart. The $\ell^2$-weighted sum of the selected errors is $o(1)$. The first error times $C\ell^3$ bounds the misclassified volume. Uniform continuity controls the change on each side, and the concave power $2/5$ preserves vanishing weighted means. Comparing graph and plane integrals uses $|\nabla\phi_i^2|\le C/\ell$ and both errors, at cost $C\ell^2$ times their sum. Continuity of $S$, uniform continuity of traces and $\sum_i\phi_i^2=1$ on the surface give (2).

For both the local lower infimum and upper trial the replacement error summed over the layer is $o_R(h)$ at fixed $R$. Indeed a nonpositive-energy competitor localized to a ball has normalized density $\sigma$ with $\int\sigma^{5/3}\le C\ell^3$ by the same kinetic inequality. Compare to the step by Hölder and (2). The upper trial uses the bounded normalized spectral density of the step. The same estimate applies to the bulk phase integrals, and the additional partition shift costs $O(h^2/\ell)$ after summation.

Use (II) in the [finite step calculation](interface.md). The localization and tail errors sum to $O(h(1+\log R)/R)$. The normalized trial density and the phase density are bounded on this layer of volume $O(Rh)$, sufficient for (1). These estimates prove (1), without a regularity assumption on the zero level set of the screened potential.

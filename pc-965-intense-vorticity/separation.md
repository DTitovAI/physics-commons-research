# Where the weakened conditions differ

Two elementary tests of the hypotheses in [the proof](proof.md). These tests concern the inputs to the estimates. They make no assertion of blow-up for other inputs.

## Failure of every uniform positive power at weak points

Let $\eta$ be a smooth radial cutoff equal to one on the unit ball and zero outside the ball of radius two. Take the initial vorticity
$$
 w_0(x)=4\eta(x)(-x_2,x_1,0).
$$
It is compactly supported and divergence free. Its Biot–Savart velocity is divergence free and belongs to every inhomogeneous $H^m$ with $m\ge0$. Indeed the multiplier at low frequency is bounded by $C/|\xi|$, locally square integrable in dimension three, and the vorticity transform is bounded and rapidly decreasing. The curl of this velocity equals $w_0$.

For a short strong evolution from these data the spatial Lipschitz constant of vorticity is bounded uniformly up to time zero by smooth local theory. Thus for $f(x),f(y)>1$ the sine is at most $C|x-y|$ by subtracting the vectors before taking the cross product. Such points exist, including near $(1/2,0,0)$ for small times. The high-only hypothesis holds.

At $(a,0,0)$ and $(0,a,0)$ with $0<a<1/2$, the initial vectors are orthogonal, while the distance is $\sqrt2 a$. For any prescribed $K<\infty,\beta>0$ take $a$ so small that $K(\sqrt2 a)^\beta<1/2$. Because both vectors at this pair are nonzero, continuity gives an open set of violating pairs over a positive time interval. Thus there is no global uniform positive power including all weak points, even in the a.e. formulation. This separates the new hypothesis from the earlier global one on actual short solutions.

## The logarithmic allowance at intense points

For a static test choose a smooth compactly supported solenoidal field $w_*$ equal to $3e_3$ on the unit ball, for example the curl of a cutoff of $3(-x_2,x_1,0)/2$. Let $b$ be the curl of $(0,0,y_2\chi(y))$ with $\chi$ smooth, equal to one near zero and supported inside radius $1/2$. Thus $b(0)=e_1$ and $b(e_1)=0$. Put
$$
 w_\epsilon(x)=w_*(x)+\mu(\epsilon)b(x/\epsilon),\quad 0<\epsilon<1/2 .
$$
The perturbation difference for points distance $r\le1$ apart is at most
$C\mu(\epsilon)\min(1,r/\epsilon)\le C\mu(r)$
by concavity and monotonicity. Accordingly the high-only sine bound at threshold one has uniform coefficient in the new modulus. At $0$ and $\epsilon e_1$ both magnitudes exceed one and the sine is $\mu(\epsilon)/\sqrt{9+\mu(\epsilon)^2}$. Its ratio to $\epsilon^{1/3}$ is unbounded. The distinction here is uniformity over the family. Each individual smooth field has a finite ordinary high-only coefficient.

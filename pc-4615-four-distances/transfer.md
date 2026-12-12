# Recovering the profile and a consistency test for two-point closure

PC‑4615 · Companion to [the single separation bound](proof.md) and [four-radius certificate](four.md)

## A uniform reconstruction, including the origin

Let $f(h)=(\Phi(\sqrt n\,h))_{n=1}^4$, $A=[f(r_1),\ldots,f(r_4)]$ and $w(h)=A^{-1}f(h)$, with the four designed radii from (8). Then $w(0)$ is the vector used there. For the whole corrected response of (3),
$$
 Y(h)=\sum_i w_i(h)Y(r_i),\qquad
 \sup_{0\le h\le\pi}\|w(h)\|_1<5.415841181,\qquad
 \sup_{1\le h\le3}\|w(h)\|_1<1.6747 .                        \tag{13}
$$
The identity holds for all $h$ by expansion in the forced shells. The norm bounds apply to those particular intervals. With the noise model of (11), recovery of the **whole profile** on $[0,\pi]$ in the uniform norm has the same minimax enclosure (11), since recovery at zero alone already entails that lower bound.

Here is a check of the uniform numerical step in [certificate.py](certificate.py). Write $f_0$ for the vector truncated after degree 24 in $t=h^2$, $M_0=A_0^{-1}$ for the polynomial matrix inverse of §3 in the companion and $M$ for that inverse rounded entrywise to 15 decimal places. For $0\le t\le10$, the first omitted term at argument squared 40 is a uniform bound $d$ for each component remainder. With $\rho$ as in that section,
$$
 \|w(h)-M f_0(h)\|_1\le
 4\|M_0\|_1\left(\rho/(1-\rho)+d\right)+8\cdot10^{-15}(1+d)<10^{-12}.
$$
This follows by the inverse perturbation bound, $\|f(h)\|_1\le4$ and the column sums of the rounding errors. A Bernstein control point of $Mf_0$ is now a four-vector. Its 1-norm bounds the contribution by convexity, so it suffices to bound the largest such norm after subdivision. The script treats $[0,10]$ and $[1,9]$ in $t$ separately.

## What the four anchors constrain

Put $G=-5B/(4h)$ and $J=15\nu(T-3S)/(2h^2)$. In stationarity, given the second moments at all separations of interest, the entire signed third-order longitudinal statistic is determined from its four values:
$$
 G(h)=\sum_i w_i(h)[G(r_i)+J(r_i)]-J(h).                     \tag{14}
$$
This concerns the signed third order carrying the spherically averaged energy transfer. It also gives a check using the signed third moments alone. In fact
$$
 \left|G(h)-\sum_i w_i(h)G(r_i)\right|
 \le 10\sqrt3\,\nu U^2\left(h^{-2}+\sum_i|w_i(h)|r_i^{-2}\right)
 \qquad (h>0).                                               \tag{15}
$$
To see this, use $J(h)=15\nu h^{-2}\sum V_k j_2(|k|h)$ and
$|j_2(x)|\le\int_0^1 |(3z^2-1)/2|\,dz=2/(3\sqrt3)$, obtained by integrating the cosine against that quadratic. Thus in units $L/U^3$ the error is $O(L^2/Re)$ uniformly on any fixed interval $[h_0,\pi]$, $h_0>0$.

For a time window of length $\Delta$ use time averages and $3U^2=\sum\overline V_k$. The additional error on the right of (15) is at most
$$
 (1+\|w(h)\|_1)\frac{\sum_k |V_k(b)-V_k(a)|}{2\Delta}.
$$
This follows by retaining the storage term in §4 of the companion and $|\Phi|\le1$. The endpoint sum is bounded by the sum of the two endpoint squared speeds integrated over space. In a short transient record this term need not be small. With the endpoint spectra it can instead be removed exactly.

There is also a sign check at **every** viscosity. With $H=\sum_{|k|^2\ge5}D_k$ and $w_i=w_i(0)$,
$$
 0.001 H\le \sum_i w_i G(r_i)=
       \sum_{|k|^2\ge5}(1-\Psi_{|k|^2})D_k
                   \le1.112 H .                             \tag{16}
$$
This follows from (8), (9) and the tighter printed enclosures $-0.112<\Psi_n<0.999$ for $n\ge5$. In particular the combination vanishes precisely when there is no mean viscous loss outside the forced band. At a single radius the signed contribution need not have this property.

These relations are constraints for the spherical stationary sector of [PC‑714](https://openrsi.foundation/openrsi-physics/#commons/p/PC-714). They give a way to reject a predicted transfer curve inconsistent with the exact balance, without imposing a Gaussian closure. They leave the second moments and the input split undetermined and do not evolve general Reynolds stresses from initial data. The error above concerns reconstruction given the anchor values. It does not estimate the error of an untested closure model.

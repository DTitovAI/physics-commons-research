# What the spatial axes mean

[Surface definition](proof.md) · [Flux limits](ends.md)

A spatial coordinate system on an abstract doublet would be insufficient to compare momentum with specified asymptotic directions if the axes were chosen after inspecting the output. The comparison trials in the limits proof are prescribed in advance. There is also a local spacetime description on every connected cut with a nonscalar answer.

## Transport at a regular point

Let $E_2$ be the reference spin plane with its average inner product. Use an orthonormal basis. At $z\in S$ its evaluation matrix $\Psi(z)$ maps the reference columns to local spacetime spinors in the chosen surface observer. Since a nonscalar reading requires $\ell>0$, $d>0$. The set where $\Psi(z)$ is invertible is open and nonempty. There define
$$
 F_z=\frac{\Psi(z)}{\sqrt{\det\Psi(z)}},\qquad
 M_z=F_z^{-\dagger} M F_z^{-1}.                                  \tag{11}
$$
Both branch choices give the same congruence. Changing the doublet basis by a unitary $U$ changes $\Psi$ to $\Psi U$ and $M$ to $U^\dagger M U$. Formula (11) is unchanged. A sign ambiguity in a local spin lift also drops out. Under rewriting in a spin frame with columns transformed by $G\in SL(2,\mathbb C)$, the local form transforms by inverse congruence. This is precisely the covector convention for a Hermitian pairing on spinors. It preserves the future cone and the determinant. Raising the spacetime index uses the chosen metric convention.

The image $F_z^{-\dagger} I F_z^{-1}$ specifies the unit time covector in this comparison. It can differ from the normal used to construct $T$. In particular the optical normal is an input to the spectral measurement and the doublet supplies its comparison frame. Both are determined by the surface. Different regular points are related by the reference isometries from the same plane. This gives a choice of identification between them, with no path-independence claim about spacetime parallel transport. At a singular evaluation one uses a regular point. A scalar output needs no spatial direction. If a chart is lost, use the selected surface normal as the rest axis for that scalar wherever this normal is fixed. At a double zero with no regular chart use a specified comparison observer for an ambient realization as in §2 of the definition. When regular spin frames do not exist we report that scalar in the stated reference space, without requiring a distinguished tangent observer at a stabilizer.

Continuity in the theorem is in the reference space of (4). Local components in (11) also vary continuously on regular evaluation patches. The inverses in (11) need not be bounded at a zero determinant. In particular we do not claim a globally continuous finite timelike field on all possible embedded surfaces.

## Comparison without a boost error

In the polar comparison basis of [the transfer argument](optical/limits.md) the eigenplane on the cut is represented by $\Psi=G V/\sqrt C$ in a unitary density identification, $G=e^{-f\Gamma/2}$. Undoing this density identification only adds a positive scalar and the fixed spin identification. Transport back to the initial comparison observer before applying (11). The determinant-one matrix then becomes $V/\sqrt{\det V}$ in Cartesian axes. In particular no constant boost survives the operation, regardless of its size.

For completeness $V=I+O(\epsilon)$ uniformly in those axes. The Schur argument gives this in $H^1$ initially and $TV=WV\Lambda$, with $W$ uniformly bounded, $\Lambda=O(\epsilon)$. On the two-sphere $H^1$ bounds every finite $L^p$ norm. Since $T I=O(\epsilon)$ in uniform norm, the uniform first-order elliptic estimate for $T$ gives $V-I=O_{W^{1,p}}(\epsilon)$ for any fixed $p>2$. One can absorb the $O(\epsilon)$ coefficient perturbation into the fixed round estimate. Sobolev embedding gives the assertion. Hence the comparison is regular at every point of sufficiently large cuts and differs from the prescribed Cartesian frame by $O(\epsilon)$. The matrix $M$ is bounded on the two ends by (9). Thus (11), expressed in those initial frames, has the same ADM and Bondi–Sachs limits. The same argument at a flat graph with a parallel initial pair gives the usual first-order flux in the corresponding inertial basis.

## A cost of dispensing with a reference space

There is a sharper issue here than the lack of a preferred finite normal. Consider **any** assignment at a marked surface point of a future causal tangent-spacetime four-vector, using only the surface metric, the two second forms, the normal connection, future and outside. Require that when those data are expressed in another normal frame its components transform as those of the same vector. The same conclusion holds for a covector written with the future energy convention. No spinorial hypothesis is involved.

Take the two data families
$$
 D_t=(X,tY,Z),\qquad D'_t=(tX,Y,Z),\qquad 0<t<1
$$
at the same intrinsic metric. Their normal bases differ by a constant rapidity of magnitude $s=|\log t|$. Write $e,e'$ for the energies in the respective input frames, $p_T$ for the common tangential component and $m$ for the assigned mass. The sum of the time axes is $2\cosh(s/2)$ times the unit bisector. In the bisector frame the energy is at least $\sqrt{m^2+|p_T|^2}$ by the mass shell, with equality precisely at zero normal spatial momentum there. Hence
$$
 \max(e,e')\ \ge\ \frac{e+e'}{2}\ \ge
 \frac{1+t}{2\sqrt t}\sqrt{m^2+|p_T|^2}.                         \tag{12}
$$
The bound is sharp. Zero normal spatial momentum in the bisector frame makes both energies equal to the right side. For example for $X=Y=\alpha I$ with $\alpha>0$, the normal which equalizes the two optical norms on the regular orbit is the bisector for these families. Taking mass times that normal on round data attains the bound with $p_T=0$.

**Implication.** Locally bounded components in the smooth input frames at **both** limiting one-ray data would force $m=O(\sqrt t)$, even without assuming a continuous vector there. For round data of fixed radius with $X=Y=\alpha I$ before the respective scalings and $Z=0$, spherical matching instead gives $m=R(1-t\alpha^2)/2$. For sufficiently small fixed $\alpha$ both families including their endpoints have strict dominant-energy realizations by the [hemisphere collar](optical/observer.md), with rotationally symmetric perturbations. Thus even boundedness at both ends is impossible for a reference-free ambient vector with that calibration. At the double zero all constant boosts fix the data. The only causal vector fixed by every such boost is zero, since the fixed subspace is tangent to the spacelike surface.

The counterargument uses the same marked point and no further normal-frame datum. It does not apply to a reference energy-momentum with the comparison rule in (4), or to additional observer input. In particular it does not forbid a finite answer on any individual cut. It explains why (11) is a local realization and why continuity of (4) cannot in general be promoted to continuity of all ambient components at once.

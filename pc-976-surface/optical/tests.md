# Dynamical strong-field tests and limits of the conclusion

[Optical rule](observer.md) · [One matrix](proof.md) · [Transfer at infinity](limits.md)

## 1. Crossing a marginal cut

Use a closed FLRW spacetime
$$
 ds^2=-d\tau^2+A(\tau)^2(d\chi^2+\sin^2\chi\,d\omega^2),
 \qquad A=1-\tau+\tau^2/2.
$$
The filling runs from the north pole to $\chi=\pi/4$. In the slice frame $R=A\sin\chi$, $k=\cos\chi$, $b=A'\sin\chi$, $x=k+b=\tau/\sqrt2$, $y=k-b=(2-\tau)/\sqrt2$, $Z=0$. The warped product Einstein tensor has
$$
 8\pi\rho=3(1+(A')^2)/A^2,\quad
 8\pi p=-(1+(A')^2+2AA'')/A^2.
$$
At zero the values are 6 and $-4$. Dominance is strict on a time neighborhood. The future expansions are $2x/R,-2y/R$. As time increases the round cuts cross from future trapped to untrapped. Reversing the parameter of the family gives the opposite traversal. At the marginal cut the prescribed boost is $\log\sqrt2$, finite and smooth through the transition. The answer is $M=R(1-xy)I/2$ and at the crossing $m/R=1/2$. A normalization requiring a nonzero spacelike mean-curvature vector fails at and on one side of the crossing.

**Nonspherical family.** Take $\chi=\pi/4+\delta F(\omega)$ for a real degree-two harmonic $F$ of both signs. At $\tau=0$ the variation of the trace of $K_T$ is zero, since the slice is umbilic of spatially constant curvature rate. For normal displacement $F$ the variation of $H$ is
$$
 -\Delta_{g_S}F-(|h|^2+\operatorname{Ric}_{\rm slice}(\nu,\nu))F
 =-(\Delta_\omega+2)F/R^2 .
$$
Here $A(0)=1$, so the $\chi$ displacement is a unit normal displacement times $F$. The variation of area radius has zero contribution to $x$ at $x=0$. Thus $x=2\delta F/R+O(\delta^2)$, and $y$ stays uniformly positive. There is a nonempty time interval with mixed outgoing signs for each sufficiently small nonzero $\delta$. At two fixed nearby times of opposite sign, chosen before shrinking $\delta$, the entire cut is on opposite sides. The forms and optical observer are smooth throughout. The two exterior spectral gaps at the reference round cut are positive by the round blocks. By continuity the pair remains isolated on a small closed time interval for small deformations. The energy and mass there remain positive by the main theorem and continuity from $m/R=1/2$. The cuts are dynamical, non-umbilic and need no convex reference embedding.

## 2. A field of pure shear and two vanishing expansions

Use the equator in the static product of time with the unit three-sphere and the hemisphere filling. Fix a nonzero smooth trace-free symmetric endomorphism $F$ on the equator (for instance the trace-free Hessian of a degree-two harmonic, with an index raised). Prescribe $X=0,\ Y=\delta F,\ Z=0$ with $\delta\ne0$ small in the initial frame. These data with the unit round intrinsic metric are realized by the cutoff construction of the [observer note, §2](observer.md). They preserve strict DEC including in spacetime on a time neighborhood. Both traces vanish identically. A choice using either expansion as a divisor fails everywhere. The normalization uses
$$
 c=\log|\delta|+\tfrac12\log\langle|F|^2/2\rangle .
$$
It is finite for each such cut. In the final frame $T=D_\omega$, $u_1=u_2=1$, $d=1$, and by (5) of the main proof $v_1,v_2\ge1$. Thus **$M=I/2$ exactly**, without computing a residual spectrum. The same value holds at $\delta=0$ by the constant stabilizer convention, even though the rapidity diverges along this path.

To test two sign changes, use $h=0$, $K_T=\delta F_2 g_S$ for a real degree-two scalar harmonic $F_2$ in the initial frame, with $Z=0$. Then $x=-y=\delta F_2$. Both expansions change sign and the ingoing norm still fixes the frame. At any fixed nonzero small amplitude the rule is regular. One can realize time variation by smoothly extending the spatial $K$ in a collar and taking $-d\tau^2+g+2\tau K$ as above. These are local spacetime examples with matter tensor given by the Einstein tensor in units $8\pi$. No particular matter equation of state is assumed.

## 3. A leading-order radiation check

To see why the scale matters, prescribe cut data in a comparison frame
$$
 g_S=r^2\omega,\quad X=I,\quad Y=(1-2m_0/r)I-N,\quad Z=0,\qquad
 \operatorname{tr}N=0,\quad \langle |N|^2\rangle=6
$$
for constant $m_0>0$. Use any smooth trace-free $N$ scaled to this norm. This is a test of the cut algebra with finite shear, without a global vacuum claim. The optical constant tends to $\frac12\log4=\log2$. Thus $C=\cosh c\to5/4$. The operator only uses traces and $Z$. With $k=1-m_0/r,\ b=m_0/r$ before the boost, write $k',b'$ for the boosted half-traces of $h,K_T$ in radius units. Then $s'=\sqrt{1+(b')^2}$, $u=s'-k'=2m_0/[r(s'+k')]$, $s',k'\to 5/4$. The ordered doublet is nearest zero for large $r$. Since $RL_*\ge |b'|$, the ceiling allows $a=s'$ exactly. Thus the unscaled linear reading $ru$ tends to $4m_0/5$, whereas (4) gives $m_0 I$ exactly for sufficiently large $r$. The general theorem also recovers the dipole.

See [the interface theorem](interface.md) for a different dynamical test where the entire ingoing second form vanishes in the limit.

## 4. A failure worth keeping explicit

Take a smooth concave warping radius $r(s)$ with derivative $+1$ near the pole, decreasing to $-1$ over a short interior interval and then constant derivative $-1$ up to a still positive terminal radius $R$. With spatial metric $ds^2+r(s)^2d\omega^2$ and $K=0$,
$$
 \operatorname{Scal}=-4r''/r+2(1-(r')^2)/r^2
$$
is nonnegative and positive somewhere. The boundary has $k=-1,b=0$. Formula (4) gives zero. This is the older [inward-sphere countertest, P §5](https://github.com/DTitovAI/physics-commons-research/blob/bcc76660ed3994ab31f7df897137fdfdf6a3f246/pc-976-boundary/proof.md). It applies to **any** rule agreeing there with the spherical mass. Flat-space vanishing is one direction only. A different extra demand of constancy through specified scalar-flat exterior shells is tested in [the second-variation theorem](variation.md).

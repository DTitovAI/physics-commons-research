# Computing the corner data

### Outer polygon

Use the reference polygon chart and the existence box of the [certificate in issue 3654](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/certificate.md) with its [root calculation](https://github.com/DTitovAI/physics-commons-research/blob/68fb081d0e2f89c0a8eb2f36fc43165e92ae7d93/pc-90397-local-shielding/check.py). This is an input to both results. In its upper-half-plane variable $t$ the potential is $\arg t/\pi$ and the derivative of the polygon map is $-K\prod_{i=0}^6(t-t_i)^{\beta_i}$, with $4\beta=(-2,-1,2,-3,-1,-2,1)$. Take $t_0=0,t_1=1$. All remaining gaps and $K$ are enclosed simultaneously at relative radius $10^{-11}$ around the decimals in [check.py](check.py).

At the lower vertex $h=t_2$ put
$$ H=K\prod_{i\ne2}|h-t_i|^{\beta_i},\quad
 L=\sum_{i\ne2}\frac{\beta_i}{h-t_i},\quad
 J=\sum_{i\ne2}\frac{\beta_i}{(h-t_i)^2}.$$
Use $z$ for the physical coordinate relative to this vertex and $\zeta=(e^{i\pi/4}z)^{2/3}$ in the sector, taking the right ray to the positive real axis. In $v=t-h$, the rotated derivative is $H v^{1/2}(1+Lv+(L^2-J)v^2/2+\cdots)$. Integration and taking the sector power give
$$ \zeta=c^{-1}v(1+p v+qv^2+\cdots),\quad
 c=(3/(2H))^{2/3},\quad p=2L/5,\quad q=(L^2-J)/7-L^2/25.$$
Thus $w=(t-h)/c=\zeta+A\zeta^2+B_0\zeta^3+\cdots$, $A=-pc$, $B_0=(2p^2-q)c^2$. The singular response is $-\Im(1/w)$, since the inverse chart is real on the whole physical boundary, regular away from the specified singularity for this response, and its singular coefficient is one. Therefore $C=B_0-A^2$. Expanding $\Im\log t/\pi$ with $r=c/h$ gives
$$ \pi(a_1,a_2,a_3)=(r,\ rA-r^2/2,\ rB_0-r^2 A+r^3/3).$$
At the upper vertex use $h=t_5$, and $H,L$ as above omitting index 5 instead of 2. The derivative exponent here is $-1/2$. After rotation to the initial side, squaring the integrated chart gives $4H^2 v(1+2Lv/3+\cdots)$. Hence $b_1=1/(4H^2 h\pi)$ and $b_2/b_1=-(2L/3+1/(2h))/(4H^2)$.

### Inner polygon

In the lower scaled domain of [scattering.md](scattering.md) take the upper-half-plane map
$$
 G(0)=-i,\qquad G'(t)=\tfrac32 e^{-i\pi/4}
 (t-b)^{1/2}(t+b)^{1/2}t^{-1/2},
 \qquad b=\left(\frac4{3\sqrt2\,\mathrm B(1/4,3/2)}\right)^{2/3},
$$
with arguments from above and Euler beta function $\mathrm B$. From 0 to $b$ the derivative points at angle $\pi/4$ and the length is $(3/4)b^{3/2}\mathrm B(1/4,3/2)=1/\sqrt2$. Thus $G(b)=(1-i)/2$, then the ray runs at angle $-\pi/4$ through that point. Reflection gives the other half. The boundary is a simple proper polygonal line and $G(t)\sim e^{-i\pi/4}t^{3/2}$ at infinity. The argument principle on large half-disks gives degree one above the graph and zero below, since the closing arc runs asymptotically through the upper sector of angle $3\pi/2$. This proves the map assertion.

In the expansion of $G$ at infinity the additive constant is zero. The expansion is uniform across the upper half-plane outside a larger disk by the convergent derivative series there. On the positive ray the constant must lie along the outgoing line through zero and by symmetry it must also be purely imaginary. Consequently
$$e^{i\pi/4}G(t)=t^{3/2}(1+\tfrac32 b^2/t^2+\tfrac3{40} b^4/t^4+O(t^{-6})).$$
With $z=G(t)$ and the same sector power at infinity this gives
$$\zeta=t+b^2/t-b^4/(5t^3)+O(t^{-5}),\qquad
 t=\zeta-b^2/\zeta-4b^4/(5\zeta^3)+O(\zeta^{-5}).$$
The three required responses are the imaginary parts of $t$, $t^2$ and $t^3+3b^2t$. Each has zero side values, finite local Dirichlet energy at the three vertices and the specified incident term with decaying remainder. Uniqueness follows by the maximum principle. Since $\Im(\zeta^{-k})=-r^{-k\kappa}\sin(k\kappa\theta)$, we obtain
$$ h_{11}=b^2,\quad h_{13}=4b^4/5,\quad h_{22}=3b^4/5,\quad h_{31}=12b^4/5.$$
In particular $3h_{13}=h_{31}$ as also required by symmetry of the energy pairing. Substitution in the formulas of [scattering.md](scattering.md) yields the bounds reported in [proof.md](proof.md). The calculation is interval propagation from the earlier certified box. It does not require an inferred radius of validity from fitting a power law.

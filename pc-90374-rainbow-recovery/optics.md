# From a radial profile to a rotation with a small correction

We give the optical facts used in [the proof](proof.md), following the reduction in [Zhang and Cui, §§1–4](https://github.com/DelicateNorman/unlabeled-rainbow-angles/blob/30f655f55096bc700fdfbbbb799369aafcdc6091/proof.md). We use turns on the circle, so their correction in radians is divided by $2\pi$.

Set $A=16/9$, $x=\cos^2 t$ and
$$
 F(x)=2\int_0^1 g'(x+(A-x)v^2)\,dv .
$$
The disk $|x-1|<2$ is convex, so $F$ is holomorphic there and bounded by $0.002$. The [problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90374) specifies
$$
 T(t)=\arccos(\cos t/\sqrt A)+\cos t\sqrt{A-x}\,F(x).
$$
The normalization $g(A)=0$ and derivative bound make the family uniformly bounded on the disk. Normal-family compactness preserves all constraints. Local uniform convergence gives uniform convergence of the physical indices on $[0,1]$. Indeed both radius and index converge uniformly as functions of optical radius $q\in[0,\sqrt A]$, and
$$
 r'_g(q)=A^{-1/2}\exp(g(q^2))\,(1+2q^2 g'(q^2))
$$
has a common strictly positive lower bound. The inverses therefore converge uniformly too.

For the base turn the first two derivatives are
$$
 \frac{\sin t}{\sqrt{A-x}},\qquad
 \frac{(A-1)\cos t}{(A-x)^{3/2}} .
$$
The second exceeds $0.37$ up to $\pi/4$, the first exceeds $0.62$ thereafter. On $0\le x\le1$, Cauchy estimates give $|F'|\le0.002,\ |F''|\le0.004$. The absolute values of the first two derivatives of $x(t)$ are bounded by 1 and 2. For $\sqrt{A-x}$ the corresponding bounds are $0.57,1.51$, from $1/(2\sqrt{A-1})$ and $1/\sqrt{A-1}+1/(4(A-1)^{3/2})$. By the product rule the correction to the first derivative is below $0.007$ and that to the second below $0.03$. For the latter one may sum
$$
 (4/3+2\cdot0.57+1.51)0.002
 +2(4/3+0.57)0.002+(4/3)0.008<0.03.
$$
Thus $T'(0)=0$ and, for real $p\ge2$, the minimum of $2pT(t)-2t$ occurs at the unique solution of $T'(t)=1/p$ before $\pi/4$. In particular every fixed observed minimum varies continuously with the profile.

Let $B=T''(0)$. Then $|B-3/\sqrt7|<0.03$ and $|T(0)-\arccos(3/4)|\le0.002\sqrt{A-1}$. These estimates give $0.22<T(0)/\pi<0.24$ and ratios of any two $B$'s in $(0.9,1.1)$. For example $\cos(0.71)>3/4>\cos(0.74)$ follows from the alternating Taylor bounds, and $3.14<\pi<22/7$ suffices.

The inverse $t=t(z)$ of $T'$ is odd analytic near $z=0$, since $T$ is even analytic and $B>0$. For the uniform real expansion, $t(1/p)=O(1/p)$ by the lower bound on $T''$ up to the minimum. All fourth derivatives near zero are uniformly bounded by analyticity in a fixed small complex disk and the bound on $F$. Taylor expansion gives $t(z)=z/B+O(z^3)$ uniformly for small positive $z$ and
$$
 \frac{Y_g(p)}{2\pi}=pa+e(p),\qquad
 a=T(0)/\pi,\qquad e(p)=\frac{T(t(z))-T(0)-z t(z)}{\pi z}
 =-\frac{1}{2\pi Bp}+O(p^{-3}),\qquad z=1/p .
$$
The correction is an odd analytic germ in $z$. It increases strictly to zero for sufficiently large positive $p$, by the nonzero leading coefficient. The negative indices of the proof are the odd extension, obtained by symmetrizing the folded measurements.

Finally, the slope and correction germ recover the turn near zero. Differentiate $\pi z e(1/z)=T(t(z))-T(0)-z t(z)$ to obtain $-t(z)$. This recovers the inverse, hence $T'$ and $T$ locally. Equal turns give equal $F$ near $x=1$ by the nonvanishing factor there, hence on the disk by the identity theorem. In the Taylor series of $g'$ about $A$, the coefficient of $(x-A)^j$ is multiplied in $F$ by $2\int_0^1(1-v^2)^j\,dv>0$. Thus equal $F$ implies equal $g'$ near $A$ and on the disk. The imposed boundary value fixes $g$.

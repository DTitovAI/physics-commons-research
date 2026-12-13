# A check with two interacting families and unbounded initial variation

**PC-5167 · Denis Titov, Independent researcher**

Consider, near $(w,z)=(1,-1)$, the following smooth state and its flux. Translate both by their reference values so the reference state is zero.
$$
 U=\frac{(1,w^2+2z^2)}{w-z},\qquad
 f(U)=\frac{(z,zw^2+2wz^2)}{w-z}.
$$
Writing $R=1/(w-z)$, direct differentiation gives $\det(U_w,U_z)=-(2w+4z)R^3$. The characteristic pairs have directions $U_w,U_z$ and speeds $z,w$. Also $\det(U_w,U_{ww})=-2R^3$ and $\det(U_z,U_{zz})=4R^3$. Thus the two integral curves are curved, although both derivatives of speed in their own directions vanish. The speed-to-curvature smallness condition holds with zero left side.

For any continuous functions $W,Z$ close to $1,-1$, of common period $m$ with $\int_0^m(W-Z)=1$, write $A' = W$, $B'=Z$, $A(0)=B(0)=0$. Solve
$$
 x=A(\xi)-B(\xi-t),\qquad w=W(\xi),\quad z=Z(\xi-t).
$$
The spatial map has strictly positive derivative bounded below and the resulting state has period one. All smooth entropy densities satisfy $((w-z)P)_{wz}=0$ by compatibility. Thus they have the form $P=(g(w)+h(z))/(w-z)$ and $Q=(zg(w)+wh(z))/(w-z)$ up to a flux constant. Their potentials, up to the corresponding linear term in time, are
$$
 \int_0^\xi g(W(s))\,ds+\int_0^{\xi-t} h(Z(s))\,ds.
$$
This proves conservation directly with continuous initial profiles. Both initial components can have infinite variation. For instance take $m=1/2$, add to each reference value a small multiple of a continuous periodic function made from triangular tents on $[m2^{-k-1},m2^{-k}]$ of heights $1/(k+1)$, $k\ge0$, and subtract its mean. The monotone change of spatial variable preserves variation. Local smooth invertibility excludes a BV state.

In the notation of [reconstruction.md](reconstruction.md), $R_1=(w-l_2)/(w-z)$, $R_2=(l_1-z)/(w-z)$, $S_1=zR_1$, $S_2=wR_2$ are independent of the label in each family. The diagonal kernels vanish. The other two are $(l_1-l_2)/(l_1-b)^2$ and $-(l_1-l_2)/(a-l_2)^2$. The exact potentials are $A(\xi)-l_2\xi$ and $l_1(\xi-t)-B(\xi-t)$. The speeds in the cycle test are the averages of $Z,W$, so $T_*=m$. At $t+m$ the same pattern occurs translated by $\int_0^m Z$. [diagnostic.py](diagnostic.py) compares independent numerical evaluation of the contraction to these formulas for two triangular profiles. This is an example for the conservative reconstruction. No claim of viscous attainability of the rough profile is necessary.

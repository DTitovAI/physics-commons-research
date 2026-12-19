# Rigidity for magnetic motion with finitely many positive planar eigenvalues

Denis Titov · Independent researcher · [PC-90353](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90353)

## Theorem

On an open disk suppose $b=\sum_{j=1}^s b_j$ with $s$ finite, each $b_j$ nonzero, real analytic and real, and $\Delta b_j=4\rho_j^2 b_j$ with distinct $\rho_j>0$. For the system
$$
 \dot x=u,\qquad \dot y=v,\qquad \dot u=bv,\qquad \dot v=-bu,
$$
a polynomial in velocities with analytic coefficients, conserved at all velocities and independent of energy somewhere, forces a nonzero Euclidean Killing field annihilating $b$. This answers the question affirmatively at $s=2$, $\rho_j=k_j/2$. Each component has that same symmetry since the generator commutes with the Laplacian and the components are polynomial spectral projections of $b$.

Xinglang Zhang and Zhiqing Cui's [problem and supporting note](https://github.com/DelicateNorman/magnetic-mirror-integrals/blob/ba4892d84eceeb2458529fbdd5f541f6401192f4/proof.md) provide the complex direction identities, the finite exponential argument and the leading-symbol restriction. They prove rigidity for several classes, including finite angular measures. The issue is the remaining local analytic class, for example their integral (19). The step here is to characterize *all* germs passing the high-degree restriction by an elementary contour basis, then detect a nonzero second-order centered moment with one complex position coordinate fixed. The supplements [hierarchy](hierarchy.md) and [contours](contours.md) form part of the proof.

## 1. A constraint from low velocity degrees

Write $z=x+iy,\ w=x-iy,\ p=u+iv,\ q=u-iv$ and use capitals for complexified fields. Locally $z,w$ vary independently. The conservation equation reads
$$
 (p\partial_z+q\partial_w)F=iB(p\partial_p-q\partial_q)F. \tag{1}
$$
If $F_0=F(z,w,0,0)$ is constant, on $q=0$ all positive powers of $p$ vanish by coefficient recursion where $B\ne0$, and likewise on $p=0$. Subtract the constant and divide by $pq$. The result is again an integral. Repeat until $F_0$ is nonconstant, which must happen since the original integral was independent of energy. We work on a small polydisk where $B\ne0$ and both derivatives of $F_0$ are nonzero. Such a real base point exists by analytic nonconstancy and reality.

The linear coefficients are $F_{0,z}/(iB)$ and $-F_{0,w}/(iB)$. The mixed equation at $pq$ implies $F_{0,w} B_z-F_{0,z} B_w=0$. Use the particular primitive
$$
 V=\sum_j \rho_j^{-2} B_{j,w},\qquad V_z=B .
$$
The restriction of (1) to $q=0$ after cancellation of $p$ is solved by a polynomial in $V+p/i$ with coefficients depending only on $w$. This follows directly by translating the variable $p$. Hence $F_0=P(w,V)$, where $P$ has positive degree $n$ in its second variable and analytic coefficients in $w$. Its leading coefficient $c(w)$ is nonzero on a smaller patch. Thus
$$
 P_w(w,V) B_z+P_V(w,V)\mathcal D=0,\qquad
 \mathcal D= V_w B_z-B B_w . \tag{2}
$$
The first derivative of $P$ here holds its second argument fixed. We use the same condition after swapping $z,w$ if necessary, with the primitive then taken in the other variable. This follows from $p=0$ and does not require continuing $F$ globally.

## 2. A constraint from high velocity degrees

Suppose there is no symmetry. By [the hierarchy calculation](hierarchy.md), including elimination of the finite exponential case, there is a **single** Laurent polynomial $G(t)=\sum_{d=-r}^r g_d t^d$ with $r\ge3$ and both extreme coefficients nonzero such that each component obeys
$$
 B_{j,zw}=\rho_j^2 B_j,\qquad
 (z\partial_z-w\partial_w) B_j
   -\rho_j\sum_d d g_d D_{j,d} B_j=0. \tag{3}
$$
Here $D_{j,d}=\rho_j^{-d}\partial_z^d$ for $d\ge0$, and $D_{j,d}=\rho_j^d\partial_w^{-d}$ for $d<0$. Negative indices denote genuine derivatives in the other variable.

The [contour calculation](contours.md) shows that (3) extends each germ to an entire function. After possibly swapping the two position variables, there is a ray to infinity in $z$ with $w$ fixed on the patch, on which $B_z$ and $V$ are eventually nonzero, $|V|$ grows faster than any power of $|z|$ and
$$
 \frac{\mathcal D}{V B_z}=
 \frac{-2+o(1)}{\tau\Lambda\, \phi''(1)} . \tag{4}
$$
Here $\phi''(1)\ne0$ and $|\tau|\Lambda$ is a strictly positive power of $|z|$ times a constant. In particular the quotient tends to zero but is not exponentially small.

## 3. Contradiction

Fix any $w$ on the patch. Equation (2) extends to all $z$ by the identity theorem, since the coefficients of $P$ at this $w$ and their first derivatives are just constants. Divide by $V^n B_z$ on the ray. This gives
$$
 c'(w)+O(|V|^{-1})+
 \left(nc(w)+O(|V|^{-1})\right)\frac{\mathcal D}{V B_z}=0.
$$
Taking the limit first yields $c'(w)=0$. Then the equation requires the quotient to be $O(|V|^{-1})$, contradicting (4). This proves symmetry on an open patch, hence throughout the disk by real analyticity. The argument uses the whole polynomial identity at ordinary time. It does not claim a three-dimensional integral or address integrability on just one energy shell.

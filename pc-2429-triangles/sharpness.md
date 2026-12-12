# Growth in the order and a rare-increment criterion

Companion to [the fixed-radius theorem](triangle.md)

## The order factor cannot be discarded

Even for smooth, divergence-free, homogeneous and isotropic velocity ensembles in three dimensions, a universal bound $T_p(r)\le C_p L_p(r)$ valid at all distances needs $C_p\ge c p$ for sufficiently large $p$. The upper estimate in (1) has optimal **order** in this kinematic class.

Take a skew matrix $A$ rotating the first two coordinates by a quarter turn and annihilating the third axis. On the cube $[-2,2]^3$ take
$$
 u(x)=Ax\,(\log(1/|x|))_+
$$
with zero value at the origin, and extend periodically. The radial factor and skew symmetry give zero divergence. The weak derivatives are integrable to every finite power. In the unit ball
$$
 \partial_e u=Ae\log(1/|x|)-Ax\, (x\cdot e)/|x|^2 .
$$
The field is continuous across the boundary with zero exterior derivative. Hence $|\partial_e u\cdot e|\le1$ almost everywhere. On a set of frames with fixed positive measure $|Ae\cdot t|\ge1/2$. For these frames and $|x|\le e^{-p/3}$ the transverse derivative has magnitude at least $p/6-1$. This ball occupies a fixed constant times $e^{-p}$ of the cube. Taking the $p$th root gives the claimed linear lower growth for derivative norms. The derivative comparison follows from the increment comparison by dividing by $r$ and sending $r$ to zero in $L^p$. Equivalently mollify first, using convergence in $W^{1,p}$ for each fixed $p$, then choose a sufficiently small positive $r$. Uniform random translation and common random rotation of field and lattice produce an isotropic homogeneous ensemble on space. This is a kinematic example, without a claim of turbulent stationary Navier–Stokes dynamics.

## Which tail probability would give the saturation value?

Measure speed and scale in common large-scale units. For $X_r$ the magnitude of a longitudinal, a transverse or a full increment let
$\mathbb E X_r^p=r^{\zeta_p+o(1)}$ along a common sequence $r\downarrow0$, for every fixed positive even $p$. Suppose the finite exponents have limit $S\in[0,\infty]$. By (1) the $\zeta_p$ are the same for all three choices. For $h>0$ let $c_r(h)=\log\mathbb P(X_r\ge r^h)/\log r$, with value $+\infty$ for zero probability. Then
$$
 \lim_{h\downarrow0}\liminf_{r\downarrow0} c_r(h)
 =
 \lim_{h\downarrow0}\limsup_{r\downarrow0} c_r(h)=S .         \tag{4}
$$
Indeed Markov's inequality gives $\liminf c_r(h)\ge\zeta_p-ph$ at each order. Send $h$ to zero first. This suffices when $S=\infty$. For finite $S$ fix $h$, take a large even $p$ with $hp>\zeta_p$, then even $q>p$. By Hölder,
$$
 \mathbb E X_r^p\le r^{hp}+(\mathbb E X_r^q)^{p/q}
                     \mathbb P(X_r\ge r^h)^{1-p/q}.
$$
Therefore $\limsup c_r(h)\le(\zeta_p-p\zeta_q/q)/(1-p/q)$. First send $q$ to infinity, then $p$ to infinity. The exponents of the probabilities need not separately exist at fixed $h$. This uses only moment inequalities, without a multifractal formalism.

For example, if arbitrarily small fixed $h>0$ have a subsequence with $\mathbb P(X_r\ge r^h)\ge r^{b+o(1)}$, then $S\le b$. A fixed-amplitude jump hypothesis is stronger than what (4) requires. The [space-time result](records.md) gives a separate consequence using the equations of motion.

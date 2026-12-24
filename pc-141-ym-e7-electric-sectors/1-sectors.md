# 1. Finite Wilson transfer and a reduction to selected flux sectors

Consider a compact connected simple group $G$ in a fixed faithful unitary representation $\rho$ of dimension $D$, with arbitrary global form. Use the isotropic Wilson action of [YM-A1](https://openrsi.foundation/openrsi-physics/yang-mills/YM-A1/) at $b>0$, in the shifted convention
$$
 k_b(u)=\exp[-b(D-\operatorname{Re}\operatorname{Tr}\rho(u))].
$$
Use product probability Haar measure and one edge for each positive link. Multiplying each plaquette weight by a constant has no effect on a vacuum-normalized transfer. Spatial sides are periodic integers at least two. Let $V$ be the spatial site count. Bare parameters and lattice spacing $a$ must be those selected in [YM-D15](https://openrsi.foundation/openrsi-physics/yang-mills/YM-D15/). No change of global form or action is implicit.

## The finite space and the logarithm

The time slice has link space $X=G^{3V}$ and vertex gauge group $G^V$. Let $\Pi$ be vertex averaging. The physical slice is the invariant part $\Pi L^2(X)$, equivalently the $L^2$ space on the compact gauge orbit space with pushed-forward Haar measure. Let $W$ be the spatial plaquette product and $C$ the tensor product of link convolutions by $k_b$. In temporal gauge the one-step kernel on the two boundary slices is $W^{1/2} C W^{1/2}$. Integrating the time links averages one endpoint over all vertex gauges, because each time link acts by the gauge transformation at its spatial vertex. Simultaneous endpoint gauge transformations preserve the kernel. Thus the transfer is
$$
 S=\Pi W^{1/2} C W^{1/2}\Pi .
$$
Gluing two steps restores one whole interior spatial weight. Periodic time gives the operator trace. Cylinder functions on a half-slab give boundary vectors by integrating the off-slice variables against the half-weights. Gluing to the reflected half computes their inner products, after gauge projection. Slice functions times a strictly positive boundary factor already span a dense subspace at fixed cutoff. In particular no electric sector has been discarded in this description.

For clarity, the character of $R=\rho\oplus\bar\rho$ is twice the real trace. The exponential series of $k_b$ is a positive sum of the characters of all tensor powers of $R$ including power zero. Every irreducible occurs. Indeed the span of the matrix entries of those powers is a self-adjoint algebra separating points by faithfulness, so is dense by Stone–Weierstrass. Orthogonality would exclude a missing irreducible. By Schur orthogonality each Fourier multiplier is strictly positive. The sum of eigenvalues with multiplicities of a single convolution is $k_b(1)=1$ by the series at the identity. Consequently $S$ on the physical space is positive trace class and injective, using the invariance and strict positivity of $W$. The diagonal trace formula follows also from the uniformly convergent character expansion at each fixed cutoff.

The averaged kernel is strictly positive and continuous. A top eigenfunction can be taken nonnegative by replacing it with its modulus, and then is strictly positive by the eigenfunction equation. Equality in the modulus comparison forces constant phase, so the top eigenvalue $\lambda_0$ is simple. Write $\Omega$ for its positive unit eigenvector. The physical transfer $T=S/\lambda_0$ has spectrum in $[0,1]$ with no zero eigenvector. The spectral logarithm $H=-a^{-1}\log T$ is self-adjoint on the vectors with finite squared log moment and has kernel $\mathbb C\Omega$. Zero may be an accumulation point of the transfer spectrum. These statements are at finite regulator. This is the usual transfer construction, included to specify exactly which operator is tested.

## Electric characters and a Markov operator

Multiplication of all links crossing a spatial seam by a common center element gives an action of $A=Z(G)^3$. Moving a seam amounts to a vertex gauge change. Spatial plaquettes are unchanged, and matching seam factors at both ends cancel in each time plaquette. Hence the action on the gauge orbit space preserves the measure, commutes with the transfer and fixes $\Omega$. It is free almost everywhere. For any nontrivial shift choose an affected direction and an irreducible constituent of $\rho$ sensing that element. Its character on a straight winding loop is multiplied by a nontrivial scalar. Its zero set has probability zero, since the holonomy is Haar and the character is analytic and nonzero at the identity. Take the union over the finitely many shifts. A Borel transversal exists off this null set, for instance by ordering a countable separating system of continuous real functions lexicographically. This also provides equivariant choices on invariant zero sets of functions below.

Ground-state conjugation gives the stationary probability $d\pi=\Omega^2 dx$ and the positive, reversible Markov operator $P f=T(\Omega f)/\Omega$ on the gauge orbit space. Here and below positive means both positivity-preserving and positive as a quadratic form. Write the character group additively as $\widehat A=B^3$ with $B=\widehat{Z(G)}$. A charge $\chi$ means $f(cx)=\chi(c)f(x)$ with $\chi(c)$ a complex number of modulus one. All characters occur by the transversal. Reflections invert a coordinate of the charge, and on a spatial cube permutations of the three axes act as well. These facts use the real trace and equal couplings. They are unrelated to the eigenvalues of charge conjugation alone.

Fix an integer stride $n\ge1$. Write $Q=P^n$ and
$$
 \mathcal E(f)=\langle f,(I-Q)f\rangle
  =\tfrac12\mathbb E|f(X)-f(Y)|^2,\qquad (X,Y)\sim\pi(dx)Q(x,dy).
$$
Let $g$ be the gap of $Q$ on invariant functions (neutral sector, constants removed), $d_\chi$ its least energy at unit norm in a nontrivial character and $D_*=\min(g,\min_{\chi\ne0}d_\chi)$. Throughout, "invariant" here means invariant under $A$ in addition to the vertex gauge condition. The actual full physical gap is $-\log(1-D_*)/(na)$. For fixed $\tau>0$ and $n=\lceil\tau/a\rceil$, uniform positivity of $D_*$ is equivalent to the simply connected estimate of [YM-E7](https://openrsi.foundation/openrsi-physics/yang-mills/YM-E7/). A lower bound $D_*\ge d>0$ gives the rate $-\log(1-d)/(2\tau)$ once $a\le\tau$. A rate $\Delta$ gives $D_*\ge1-e^{-\Delta\tau}$. All uniform statements mean first all sufficiently large physical tori, then all sufficiently fine meshes on each, with constants independent of both.

## A reduction using the spatial symmetries

Let $r$ be the exponent of $B$, taken as one for the trivial group. On a cube, for each prime $p$ dividing $|B|$ and each one-dimensional subspace of $B[p]=\{u:pu=0\}$ over $\mathbb F_p$, choose one nonzero generator $u$. Form a list $\mathcal F$ from the following rows.

* For odd $p$ include $(u,0,0)$.
* For $p=2$ include $(u,u,0)$ and $(u,u,u)$.

On a rectangle without the full permutations one may instead take one generator of every order-prime subgroup of $B^3$. Use the convention that a minimum over an empty list is infinite. Then
$$
 \boxed{\displaystyle
 \min\left\{\frac g{16},\ \min_{\eta\in\mathcal F}\frac{d_\eta}{8r^2}\right\}
 \ \le D_*\le\min\{g,\min_{\eta\in\mathcal F} d_\eta\}.} \tag{1}
$$
For a cube with $Z(G)=\mathbb Z_3$ the list has **one** character. With $d_1=d_{(1,0,0)}$ the sharper bound is
$$
             \min\{g/16,d_1/8\}\le D_*\le\min\{g,d_1\}. \tag{2}
$$

**Proof.** Let a unit vector $f$ have nontrivial charge $\chi$ and energy $\delta<g/16$. Its modulus is invariant. The edge formula gives $\operatorname{Var}_\pi |f|\le\delta/g$. For integer $s\ne0$ set $R_s(z)=|z|(z/|z|)^s$, with zero mapped to zero. This is $|s|$-Lipschitz by the chord formula in polar coordinates. Thus $R_s(f)$ has unchanged norm, charge $s\chi$ and energy at most $s^2\delta$.

To add charges of functions $f_1,f_2$, use the product of their phases times the smaller modulus, set to zero at any zero. At fixed second argument this map is projection onto a disk followed by a rotation, and the same holds for the other argument. Hence the square root of its energy is at most the sum of the two square roots. For moduli $u_1,u_2$ of copies of $f$ related by symmetries and powers, $\int u_1 u_2\ge1-2\delta/g$ by bounding the covariance below. Therefore
$$
 \int\min(u_1,u_2)^2=1-\tfrac12\int |u_1^2-u_2^2|
 \ge 1-2\sqrt{\delta/g}\ge1/2 .
$$

If $\chi$ has order $l$, replace it by $(l/p)\chi$ for any prime divisor $p$ of $l$. On a cube for odd $p$, subtract the reflection in one nonzero coordinate. This leaves just twice that coordinate. Permute it to the first axis, then multiply by an integer of absolute value at most $p-1$ to obtain the listed generator. For $p=2$, either the three entries agree and already give a diagonal entry, or subtract a transposition of unequal coordinates. The result has two identical nonzero entries and one zero. On a general rectangle no subtraction is needed after taking a power and choosing a generator of its line. The product of all absolute power multipliers is at most $l\le r$. There is at most one two-function operation, costing at most a factor four in energy and two in squared normalization. This proves (1). For exponent three on a cube the powers can all be chosen with absolute value one, proving (2).

**Rectangular refinement.** On a Wilson rectangle the three reflections still act. Thus for odd primes one only needs a generator on each of the three axes for each line of $B[p]$, keeping the binary part of the rectangular list unchanged. In the proof simply omit the permutation after reflection. For $SU(3)$ this gives (2) with the minimum of the three axial deficits in place of $d_1$. On a cube the one axial test is necessary in the abstract symmetry class when the neutral gap is given, by the example below.

## Why both binary tests matter in this symmetry class

In the abstract reversible setting take the uniform space $A$ times an independent fair bit. Choose a subgroup $H$ of characters stable under the spatial symmetries. Use the mixture of the identity, averaging over the annihilator of $H$ and the bit, and complete averaging with weights $1/4,3/4-\epsilon,\epsilon$ for $0<\epsilon<1/4$. The matrix is strictly positive and injective. Exactly the nonconstant characters in $H$, independent of the bit, have eigenvalue $1-\epsilon$ and every other nonconstant mode has eigenvalue $1/4$. For a binary line take either the even-parity plane on that line or the diagonal line. Each misses the other's test. For an odd line take its full cube. For rectangles with no symmetry take a single omitted prime line. Thus one cannot remove any listed test using just the stated abstract symmetries (on rectangles this last example assumes no sign symmetry either). These examples make no claim about realization by Wilson actions.

[Next, tests by invariant sets and finite labels](2-tests.md)

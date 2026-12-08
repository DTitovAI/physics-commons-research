# A spectral-window certificate and a nonzero continuum Maxwell example

**PC-3278.** In a bounded, perfectly conducting prism an exact two-mode window, every larger finite spectral window containing it, the full physical Maxwell space and its positive-frequency sector all give the same signed crossing count. The count is $+1$ or $-1$ according to the bias. The construction uses the two planar coordinates of a three-dimensional cavity. It defines a local marker at fixed volume. No identification with an infinite-volume Chern number is assumed.

## 1. Window theorem

Let $H$ be self-adjoint, let $\omega$ belong to its resolvent, and use the Pauli matrices $X,Y,Z$ in that order, with $Y_{12}=-i$. For bounded self-adjoint coordinates $x_c,y_c$ on the chosen field space put

$$
L(t)=Z\otimes(H-\omega)+tV,\qquad
V=\kappa(X\otimes x_c+Y\otimes y_c),\qquad
0\le t\le1,\quad \|V\|\le v .
$$

For a constrained field space take the orthogonal compressions of the two multiplication operators in energy coordinates. Their commutation is unnecessary. Suppose that the spectral projection onto some window $|H-\omega|<\Lambda_0$ with $\Lambda_0>v$ has finite rank. Compact resolvent suffices. Suppose $L(1)$ is invertible. Define the local integer by spectral flow along $L(t)$, counting negative-to-positive crossings positively. We use gap-continuous self-adjoint Fredholm flow, in particular homotopy invariance with invertible ends and additivity on direct sums [1].

**Theorem.** Let $P$ reduce $H$ and contain every state with $|H-\omega|<\Lambda$, where $\Lambda>v$. Use the same letters for projections doubled by the identity. Define

$$
Q=1-P,\qquad
\epsilon_\Lambda=\frac{v^2}{\Lambda-v},\qquad
g=\|L(1)^{-1}\|^{-1}.
$$

If $\epsilon_\Lambda<g$, compression to $P$ preserves the flow, with final gap at least $g-\epsilon_\Lambda$. For finite $P$ the integer is

$$
\operatorname{sf}(L)=\tfrac12\operatorname{Sig}\big(P L(1)P|_P\big).
$$

In particular, for compact resolvent, spectral cutoffs eventually stabilize. Alternatively, a **finite test** suffices. If one finite window has final gap $g_P>\epsilon_\Lambda$, this proves full endpoint invertibility and the same flow for every larger reducing window containing $P$. The finite test does not require knowing $g$.

**Proof.** All compressions in this argument act on the indicated ranges. In the $P,Q$ decomposition write the diagonal blocks as $A,D$ and the upper off-diagonal as $F$. The unperturbed part is diagonal. Thus $\|F\|\le v$ and $D$ is invertible with $\|D^{-1}\|\le1/(\Lambda-v)$ for the whole path. Multiplying $F,F^*$ by $s\in[0,1]$ gives Schur complement $S_s=A-s^2FD^{-1}F^*$. For finite $P$ this proves Fredholmness at all parameters, including crossings, by invertible triangular factors. For general $P$ use the fixed finite window of radius $\Lambda_0$ instead for this Fredholm test. The modified perturbation is a convex combination of the original and its block diagonal part, so its norm is still at most $v$. The fixed finite window reduces the unperturbed operator. All paths are gap-continuous by bounded norm-continuous variation on a common domain.

At $t=0$ the coupling vanishes. At $t=1$, $S_1^{-1}=PL(1)^{-1}P|_P$ and $\|S_s-S_1\|\le\epsilon_\Lambda$. Thus the homotopy keeps both ends invertible and $A(1)$ has the claimed gap. The tail contributes zero flow. For finite $P$, initial signs pair exactly and each upward crossing increases signature by two. Conversely, starting with invertible $S_0=A(1)$ and $g_P>\epsilon_\Lambda$ gives invertibility for every $s$, by the same bound. This argument works verbatim inside any larger reducing window, proving the finite test. It controls the net signed count without requiring simple crossings or convergence of their individual locations. $\square$

A position scan gives the same convention on a compact-resolvent space. At a distant center displaced by $R$ along $x$, turn on $t(V-\kappa R X\otimes I)$. The unperturbed part plus the constant shift has gap at least $\sqrt{\operatorname{dist}(\omega,\sigma(H))^2+t^2\kappa^2R^2}$ by anticommutation. If $|\kappa R|>v$ this first leg stays invertible. Moving back to the original center at full strength then has the above flow, by homotopy of the two paths with identical ends in the plane of coefficients of $V$ and $X\otimes I$. All paths there have compact resolvent.

## 2. Physical Maxwell operator

Use units with light speed one. Take an equilateral triangle $T$ with vertices $(0,0),(1,0),(1/2,\sqrt3/2)$ and $\Omega=T\times(0,1)$. The vacuum Maxwell generator on electric and magnetic fields is

$$
W=\begin{pmatrix}0&i\,\mathrm{curl}\\-i\,\mathrm{curl}&0\end{pmatrix},
\qquad \mathcal D(W)=H_0(\mathrm{curl})\oplus H(\mathrm{curl}).
$$

The electric tangential trace vanishes. Minimal and maximal curl are adjoints, giving self-adjointness. Use an ideal frequency-independent, lossless complex Hermitian weight

$$
M=I+\sigma\delta B,\quad \sigma=\pm1,\quad\delta=1/1000,
\qquad B|_{(E_x,E_y)}=Y,\quad B=0\ \text{on the other four components}.
$$

The energy-normalized generator is $H_\delta=M^{-1/2}WM^{-1/2}$ on $M^{1/2}\mathcal D(W)$. Self-adjointness follows by the adjoint rule for this bounded invertible congruence. The physical space is $\mathcal F_\delta=(M^{1/2}\ker W)^\perp$. In the original fields this is weighted orthogonality to the curl-free fields. In this simply connected cavity it implements the source-free divergence constraints and the magnetic normal boundary condition. We also treat the positive spectral space separately. The weight is an idealized complex-field model [2]. No assertion of a dispersion-free causal realization across all frequencies is needed.

The nonzero vacuum spectrum is discrete with finite multiplicities and escapes to infinity by the product-cavity decomposition [3]. Its reduced inverse $W^\dagger$, zero on the kernel, is compact. Writing $\Pi$ for projection onto $\mathcal F_\delta$, the inverse on the physical space is the restriction of

$$
\Pi M^{1/2} W^\dagger M^{1/2}\Pi .
$$

Indeed $M^{1/2}f\perp\ker W$ for $f\in\mathcal F_\delta$ and removing the output kernel component does not affect the equation. Thus the physical generator has compact resolvent. The infinite static sector will be retained only in an auxiliary estimate.

Use $x_c=x-1/2,\ y_c=y-\sqrt3/6$, so the planar radius never exceeds $1/\sqrt3$. Take $\omega=5\pi/3$ and $\kappa=12\delta$. The perturbation on the full space has norm at most $12\delta/\sqrt3<7\delta$, and the same bound holds on compression.
## 3. The vacuum doublet and its exact moments

In the simply connected product cavity [3, Thm. 3.6 and Cor. 4.1], the squared TE frequencies are positive transverse Neumann eigenvalues plus $(j\pi)^2$ for $j\ge1$. The TM values are transverse Dirichlet eigenvalues plus $(j\pi)^2$ for $j\ge0$. There is no TEM family. Write $\mu=16\pi^2/9$. The equilateral Neumann spectrum is $\mu(m^2+mn+n^2)$ for nonnegative integers $m,n$, counting both orders [4,5]. The first positive eigenvalue is double and the next at least $3\mu$. The Dirichlet ground value is $3\mu$ by the positive eigenfunction $\sin(\pi r)\sin(\pi s)\sin(\pi(1-r-s))$, where $x=r+s/2,\ y=\sqrt3 s/2$. The identity expressing this product as $(\sin(2\pi r)+\sin(2\pi s)-\sin(2\pi(r+s)))/4$ verifies the equation. Consequently the lowest positive Maxwell frequency is the TE doublet $\sqrt{\mu+\pi^2}=\omega$. Every other spectral value, including zero, is more than one unit from $\omega$.

Put $a=\pi(2x-1)/3,\ b=2\pi y/\sqrt3$. Use the real Neumann modes [4]

$$
u=\sin(2a)+2\sin a\cos b,\qquad
w=\cos(2a)-2\cos a\cos b .
$$

Direct differentiation gives eigenvalue $\mu$. At the base the $y$ derivative vanishes, on the left edge substitute $b=3a+\pi$ in $-\sqrt3\partial_x+\partial_y$, and use reflection for the right edge. Set $U=3\sqrt3/8$. The two modes are orthogonal with squared integrals $U$. For $\phi=u,w$ take

$$
E_\phi=\frac{(\phi_y,-\phi_x,0)\sin(\pi z)}{\sqrt{\mu U}},
\qquad H_\phi=-i\,\mathrm{curl}\,E_\phi/\omega .
$$

The Neumann condition gives the electric boundary condition. The curl numerator is $(\pi\phi_x\cos(\pi z),\pi\phi_y\cos(\pi z),\mu\phi\sin(\pi z))$. Each pair has unit joint norm with equal electric and magnetic parts. Let $P_0$ denote the projection onto these two pairs, in this order.

For $h=x_c,y_c$ define $F(h)_{ij}=\int_T h\phi_i\phi_j/U$ and $G(h)_{ij}=\int_T h\nabla\phi_i\cdot\nabla\phi_j/(\mu U)$. Exact integration gives

$$
(F(x_c),F(y_c))=-\frac{1215}{256\pi^3}(X,Z),\qquad
(G(x_c),G(y_c))=-\frac{729}{256\pi^3}(X,Z),
\qquad D=\int_T (u_x w_y-u_y w_x)=2\pi .
$$

The compressed field coordinates are $(8F+17G)/25$ by the curl formula. Therefore, with the matrices restricted to the pair,

$$
(P_0x_c P_0,P_0 y_c P_0)=-c(X,Z),\quad c=\frac{22113}{6400\pi^3}>0.11,
\qquad
\omega P_0 B P_0=mY,\quad m=\frac{\omega D}{2\mu U}=\frac{5\sqrt3}{6}.
$$

Here $B$ acts on the electric part only. Its upper off-diagonal matrix element is $-iD/(2\mu U)$ before multiplication by $\omega$.

**How to reproduce the moments.** The accompanying [rational calculation](verify.py) calls the second scalar mode v. It uses $r,s\ge0,\ r+s\le1$ with Jacobian $\sqrt3/2$. Expand each trigonometric polynomial into $e^{i\pi(pr+qs)/3}$ and integrate termwise. Write $b_j=i\pi j/3$ and $J_n(j)=\int_0^1 r^n e^{b_j r}dr$. At zero frequency use $1/(n+1)$, otherwise use $J_0=(e^{b_j}-1)/b_j$ and $J_n=(e^{b_j}-nJ_{n-1})/b_j$. For $q\ne0$ the simplex moment with factor $r^n$ is

$$
M_{n0}=\big(e^{b_q} J_n(p-q)-J_n(p)\big)/b_q .
$$

The moment with factor $s$ is $(e^{b_q}(J_0(p-q)-J_1(p-q))-M_{00})/b_q$. For $q=0$ integrate the polynomial in $s$ directly. This uses only Laurent polynomials in $\pi$ with coefficients in $\mathbb Q(i,\sqrt3)$. The [floating-point check](quadrature.py) is optional.

## 4. A full-space computation with a certified tail

First use the two uncompressed multiplication operators on the full space. Apply congruence by $I\otimes M^{1/2}$ to $L_\delta(t)$ to obtain

$$
K(t)=Z\otimes(W-\omega M)+t\kappa(X\otimes x_c M+Y\otimes y_c M).
$$

This differs from $Z\otimes(W-\omega)$ by at most $b_*=13\delta$ since $\omega+7(1+\delta)<13$. On the complement of the doubled vacuum pair the compressed operator has gap at least $1-b_*$. Its off-diagonal coupling to the pair has norm at most $b_*$. Hence every point on the path is Fredholm, even on the full space.

On the four-dimensional block the first-order part is

$$
D_\sigma(t)=\delta[-\sigma m C_1 C_2-12tc(C_1+C_2)],
\qquad C_1=X\otimes X,\quad C_2=Y\otimes Z .
$$

Indeed $C_1 C_2=Z\otimes Y$. The two commuting involutions have each joint sign pair exactly once, since they and their product are traceless. The four eigenvalues divided by $\delta$ are $-\sigma m pq-12tc(p+q)$ for $p,q=\pm1$. Because $1.4<m<1.5$ and $24c-m>1$, both end gaps exceed $\delta$. Initial half-signature is zero and final half-signature is $\sigma$.

The omitted material-position term has norm at most $7\delta^2$. Scale that term on the pair and the off-diagonal coupling to zero, keeping the complement fixed. At either end the Schur complement differs from $D_\sigma$ by at most

$$
e_*=7\delta^2+b_*^2/(1-b_*)<\delta/5 .
$$

Thus the ends remain invertible, and the complementary path has no crossings. This proves $\operatorname{sf}(K)=\sigma$. At both ends triangular block inversion gives

$$
\|L_\delta^{-1}\|\le
(1+\delta)\left(1+\frac{b_*}{1-b_*}\right)^2
\max\left\{\frac1{1-b_*},\frac1{\delta-e_*}\right\}<\frac2\delta .
$$

The two triangular inverse factors have norms at most $1+b_* /(1-b_*)$ and the two material factors contribute at most $1+\delta$. In particular $\omega$ is now a resolvent point. To justify flow transfer with the moving operator domain, interpolate from the identity to $I\otimes M^{-1/2}$ by positive invertibles $T$. The path $T K(t) T$ on the pullback domain stays self-adjoint Fredholm with invertible ends. Its resolvent at $i$ is $T^{-1}(K(t)-iT^{-2})^{-1}T^{-1}$, norm-continuous by bounded perturbation. This proves $\operatorname{sf}(L_\delta)=\sigma$.

## 5. Transfer to physical fields and to finite cutoffs

The circle of radius $1/2$ about $\omega$ has vacuum resolvent norm at most two. On it $\|z(M-I)\|\le(\omega+1/2)\delta<1/2$. Thus $W-zM$ stays invertible while the bias is turned on, with the normalized resolvent obtained by multiplying its inverse on both sides by $M^{1/2}$. The continuous Riesz projection has rank two throughout. At the final bias its range is in the positive physical sector.

Apply Section 1 to $H_\delta$ on the full space with $\Lambda=1/2$. The small window has rank two, $v\le7\delta$ and

$$
\epsilon_{1/2}\le (7\delta)^2/(1/2-7\delta)<\delta/8 .
$$

The full endpoint gap exceeds $\delta/2$. Every reducing subspace containing this pair has endpoint gap greater than $3\delta/8$ and flow $\sigma$. This includes the physical sector, its positive part and each finite exact spectral truncation containing the pair. Orthogonal compression in stages agrees with direct compression. In particular one need never count infinitely many static modes or take a signature of an infinite matrix.

## Context and limits

The [photonic localizer tutorial](https://arxiv.org/abs/2411.03515) motivates spectral truncation. [Schulz-Baldes](https://arxiv.org/abs/2610.34138) studies unbounded Hamiltonians with a regularized Dirac operator. The compact cavity, bounded positions and explicit low Maxwell pair here give a direct window test in a different regime. The related [PC-3282 contribution, issue 284](https://github.com/OpenRSI-Foundation/physics-commons/issues/284) treated changes in materials for an already gapped marker. Here the spectral cutoff and a nonzero continuum value are proved together. The result does not cover arbitrary discretizations, unbounded samples with continuous spectrum at the crossing, or a bulk-edge theorem.

1. [Booss-Bavnbek, Lesch and Phillips, Unbounded Fredholm operators and spectral flow](https://arxiv.org/abs/math/0108014).
2. [De Nittis and Lein, Schrödinger formalism for classical electromagnetism](https://arxiv.org/abs/1710.10148).
3. [Costabel and Dauge, Maxwell eigenmodes in product domains](https://arxiv.org/abs/1809.01509).
4. [Laugesen and Siudeja, triangular Neumann eigenfunctions](https://arxiv.org/abs/0907.1562), Section 4.
5. [Laugesen, Pan and Son, equilateral spectrum](https://arxiv.org/abs/1102.0071).

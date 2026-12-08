# Counting and locating a subleading surface band without a momentum-reflection pair

Denis Titov (DTitovAI), Independent researcher · 8 December 2026  
[PC-2621](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2621) · [Scope, sources and checks](README.md)

## 1. Result and reduction rule

We give a partial answer for a non-mirror family of finite-range rectangular lattices. Both axes are open. Both one-dimensional matrices used in the reduction depend on the unknown complex energy, and neither family is simultaneously diagonalizable. A spatial reflection of the actual horizontal propagation phases is not the equal-modulus pairing. The distinction is important here.

For $N$ columns and $M$ rows with $M$ proportional to $N$, the following statements hold inside $|E|<9$.

* A specified four-orbital Hamiltonian has exactly $NM$ eigenvalues there, counted with algebraic multiplicity. At termination strength $0\le s\le 2$ the count with an evanescent transverse wave **after** removing the common skin factor is exactly $N$ if $s>1+1/M$, zero otherwise. Equality gives a linear threshold wave.
* In the limit an explicit map $\mathcal E(u,d)$ sends a rectangle onto the leading bulk spectrum and, for $s>1$, sends a parallel line segment onto the missing surface band. It is bi-Lipschitz. The Euclidean gap in the complex plane lies between $0.69(s-1)^2/s$ and $1.31(s-1)^2/s$. Thus the branch meets the bulk precisely at $s=1$ on decreasing $s$. We also obtain the finite-width crossover.
* The ordinary right bulk waves already accumulate at the lower left. Edge membership is certified by a different transverse root, with an explicit additional decay exponent. No count is inferred just from the location of a right eigenvector peak.

Here is the general reduction used below. Partition a finite hopping matrix into primary and auxiliary orbitals. On a simply connected energy window excluding the auxiliary spectrum, form the Schur complement $E I-F(E)$ on primary sites. Suppose $F$ is a sum of products of separate-axis matrices that are polynomials in a single matrix per axis **at each energy**. Simultaneous triangularization on each axis factors the determinant into one scalar equation per tuple of one-dimensional labels. In particular if the labels and resulting scalar maps are holomorphic on a closed disk and every map takes its boundary strictly inside, Rouché gives one zero per tuple, also at coincidences. For a disk centered at zero this uses $|F_{\rm tuple}(E)|<|E|$ on its boundary. Norms of the diagonalizing matrices need not remain bounded.

A controlled bulk/surface separation then needs more than this count. One needs estimates on the one-dimensional roots, control of the implicit energy maps, and separation in the **image** of the limiting labels. We prove all three in an example where the horizontal wave requires a third, unmatched end correction. The method concerns the specified open samples and does not estimate their pseudospectra.

## 2. Hopping and termination data

Write $X$ for the forward shift $(Xv)_j=v_{j+1}$ on $1\le j\le N$ and $Y$ for its counterpart on $1\le l\le M$, with zero extension. Identities on the other factor are implicit. Put $B=|1\rangle\langle1|$ on the vertical factor. The following rational pencil specifies constant physical hoppings via residues.
$$
\begin{aligned}
 c(E)&=i/100+1/[10(E-20)],\qquad
 g(E)=2(E-29)/(E-30),\\
 P(E)&=2X+\tfrac12 X^T+4c(E)X^2,\\
 D(E)&=g(E)Y+g(E)^{-1}Y^T-2I+sB,\\
 F(E)&=iP(E)+D(E)+P(E)D(E)/20 .
\end{aligned}\tag{1}
$$
Use $F_\infty$ obtained by setting $c=i/100,\ g=2$, and constant matrices
$$
 A_{20}=\tfrac25 X^2(iI+D(20)/20),\quad
 A_{29}=-(I+P(29)/20)Y^T/2,\quad
 A_{30}=2(I+P(30)/20)Y .
$$
The actual Hamiltonian, with **no** energy in the hopping data, is
$$
 H=\begin{pmatrix}
 F_\infty&A_{20}&A_{29}&A_{30}\\
 I&20I&0&0\\ I&0&29I&0\\ I&0&0&30I
 \end{pmatrix} .\tag{2}
$$
The diagonal displacement and horizontal two-step hoppings are finite range. The bulk is translation invariant, with missing exterior sites and only the specified $sB$ terms along the bottom row in (1) and its residues. The openings are made on the physical matrix (2). The top orbital component of an eigenvector is $v$, and each other component is $v/(E-p)$ for $p=20,29,30$. Elimination gives (1) since $F(E)=F_\infty+\sum_p A_p/(E-p)$. No pole lies in the disk. For $N\ge3,M\ge2$, the commutators at distinct generic energies include nonzero $[X^T,X^2]$ and $[Y,Y^T]$ terms respectively (the diagonal termination cannot cancel the latter diagonal term). The two axes still separate **at fixed energy**.

## 3. Horizontal quantization on the entire energy disk

Conjugating with diagonal entries $2^{-j}$ gives $X+X^T+cX^2$. The horizontal bulk symbol in these coordinates is $z^{-1}+z+cz^2$. For $u=2\cos k$ define
$$
 r=(1+cur)^{-1/2},\quad
 z_\pm=r e^{\pm ik},\quad w=-1/(cr^2),\quad
 \lambda(u,E)=u/r-cr^2,\quad b=r/w . \tag{3}
$$
Use the branch near one. The three roots of $cz^3+z^2-\lambda z+1=0$ are $z_+,z_-,w$, by their elementary symmetric functions. For $|E|\le9$ we have $0<|c|<0.02$, $\operatorname{Im}c>0$, and $|c'|<0.00083$. For $|u|\le2.1$ the map in (3) maps $|r-1|\le0.025$ into itself and has derivative of modulus below $0.023$. Indeed $|cur|\le0.04305$ and the derivative of $(1+v)^{-1/2}$ is bounded by $0.536$ there. This also proves holomorphic dependence. Implicit differentiation and substitution give
$$
 |r_u|<0.012,\quad |r_c|<1.22,\quad
 |\lambda_u-1|<0.054,\quad |\lambda_c|<4,\quad |b|<0.022 .\tag{4}
$$
For example the bounds on $r_u,r_c$ use $0.536\,|cr|/(1-0.023)$ and $0.536\,|ur|/(1-0.023)$. The derivative in $c$ treats $u$ as fixed. The $\lambda$ map is injective in $u$ at fixed $E$ by integration along straight segments.

Set $L=N+1$. The boundary values $v_0=v_L=v_{L+1}=0$ for the horizontal recurrence give
$$
 \sin(Lk)-b\sin((L+1)k)+b^{L+1}\sin k=0 .\tag{5}
$$
In fact the unscaled open wave is
$$
 V_j=r^j\sin(jk)+C(w^j-r^j\cos(jk)),\qquad
 C=-\frac{b^L\sin(Lk)}{1-b^L\cos(Lk)} .\tag{6}
$$
It vanishes at $0,L$ and at $L+1$ exactly by (5) on the disks used next. It is nonzero since the three roots are distinct, and the third term is necessary in general.

For each $a=1,\ldots,N$ there is just one solution $k_a(E)$ of (5) in
$$
 |k-a\pi/L|<0.1/L .
$$
Indeed $|2\cos k|\le2\cosh(0.05)$ there. On each boundary the modulus of $\sin(Lk)$ is at least $\sin(0.1)$ (use the real and imaginary parts), whereas the two remaining terms total less than $0.023$ by (4) and $\cosh(0.15)$. Rouché proves the assertion with multiplicity one. The roots are holomorphic in $E$ by simplicity and their fixed isolating circles. Cosine is injective for $0<\operatorname{Re} k<\pi$, so (4) gives all $N$ distinct eigenvalues
$$
 \lambda_a(E)=\lambda(2\cos k_a(E),E),\qquad |\lambda_a(E)|\le2+|c| .
$$
The last bound uses the norm of the conjugated matrix. In particular
$$
 |\lambda_a(E)-\lambda(2\cos(a\pi/L),E)|<0.22/L .\tag{7}
$$
This follows from the derivative bound on cosine in the disks and (4). The explicit wave formula avoids propagating a large root forward in floating point. Use $Cw^j=-r^j b^{L-j}\sin(Lk)/(1-b^L\cos(Lk))$.

### Which reflection is absent?

In the limiting continuum $0<k<\pi$, the horizontal factors in physical coordinates are $z_\pm/2$. Their moduli agree, but their real phases are $\arg r+k,\arg r-k$. For $u\ne0$, $r$ is nonreal by $r^{-2}=1+cur$ and $\operatorname{Im}c>0$. There is no pair with opposite phases on that circle. The third root has much larger modulus. At $u=0$ the center phase is zero, so no constant shift of phase origin fixes this defect for all $u$. Nor can a fixed imaginary momentum shift make a Laurent symbol with a nonzero $+2$ coefficient and no $-2$ coefficient reciprocal. Section 5 excludes a different label giving the same energy. The convenient even parameterization by half the phase **difference** in (3) is not a reflection of the physical momentum. This specifies the sense in which we go beyond the mirror construction of [Yang and Bergholtz, Eqs. (1.1)–(1.3)](https://arxiv.org/pdf/2405.03750#page=2).
## 4. Vertical index, finite-size threshold and profiles

Conjugation by $g(E)^{-l}$ gives the real symmetric Jacobi matrix $J_s=Y+Y^T-2I+sB$. Its eigenvalues $d_m$ are simple and $-4<d_m\le 1$ by the tridiagonal recurrence and a row bound. The unperturbed matrix is negative definite. The $(1,1)$ entry of $(-J_0)^{-1}$ is $M/(M+1)$, as follows by solving the linear ramp with a unit source at the first site. A rank-one congruence therefore gives exactly one positive eigenvalue if $s>1+1/M$, a zero at equality and strictly negative eigenvalues otherwise.

For negative labels use $d=2\cos q-2$ and the vector $\sin((M+1-l)q)$, where $0<q<\pi$ and $\sin((M+1)q)=s\sin(Mq)$. At zero use $M+1-l$. For a positive label substitute
$$
 d_M^+=2\cosh\kappa_M-2,\qquad
 \frac{\sinh((M+1)\kappa_M)}{\sinh(M\kappa_M)}=s,\quad
 W_l=\sinh((M+1-l)\kappa_M) . \tag{8}
$$
The quotient is strictly increasing by monotonicity of $x\coth x$ for $x>0$. For fixed $s>1$, $\kappa_M=\log s+O_s(s^{-2M})$. To see the rate set $v=e^{\kappa_M}$. Then $s=v+(v-v^{-1})/(v^{2M}-1)$. First $v>(1+s)/2$ for large $M$ by evaluating the quotient there. This gives exponential convergence and hence $(s/v)^{2M}\to1$, yielding the stated rate. Thus
$$
 d_M^+\to d_*=(s-1)^2/s,\qquad W_l/W_1\to s^{-(l-1)}
$$
at fixed $l$ for the normalized wave. Interlacing with $J_0$ puts all the other labels on the bulk interval with mesh $O(1/M)$, including coverage of its ends up to that error.

For any mode the right primary wave is proportional to
$$
 2^{-j} V_j\,g(E)^{-l} W_l, \tag{9}
$$
using the appropriate vertical vector in each case. Equations (3), (6) and (9) also give the surface complex momenta by taking $-i\log$ of each propagation factor, modulo $2\pi$. In particular the transverse surface factor is $1/(g(E)s)$ in the limit, while the oscillatory bulk factors are $e^{\pm iq}/g(E)$. Throughout the disk $|g|\ge2(1-1/21)>1$. The horizontal wave contains the envelope $(|r|/2)^j$ and an end correction suppressed as $|b|^{L-j}$. Thus even bulk waves have two skin factors. The extra transverse exponent in the surface sector tends to $\log s$. If left profiles are desired, the transpose of the conjugated horizontal matrix is its reversal by the antidiagonal permutation. Use $V_{N+1-j}$, the same vertical eigenvector, and inverse diagonal factors as a left row on primary sites. Its auxiliary rows are that primary row times $A_p/(E-p)$.

In the crossover $s=1+\xi/M$ with $\xi$ fixed, let $d_{\max}$ denote the largest label. Then
$$
 M^2d_{\max}\to
 \begin{cases}
 x^2,\quad x\coth x=\xi,\ x>0 &\xi>1,\\
 0 &\xi=1,\\
 -x^2,\quad x\cot x=\xi,\ 0<x<\pi &\xi<1 .
 \end{cases} \tag{10}
$$
For $\xi>1$ put $\kappa=x/M$ in (8). The quotient minus one times $M$ tends to $x\coth x$ uniformly on compact positive intervals, so bracketing its unique root proves convergence. For $\xi<1$ use $q=x/M$ in the sine quotient. The limit $x\cot x$ decreases from one to minus infinity. Bracket its root at fixed interior points. This root is the top level since interlacing places only the top level above the largest unperturbed eigenvalue for $s>0$, and the bracket is eventually inside $0<q<\pi/(M+1)$. Taylor expansion proves (10).

## 5. Exact count and limiting complex spectral bands

The finite-sample prescription is to solve one equation for each pair of labels:
$$
 E=d_m+(i+d_m/20)\lambda_a(E) . \tag{11}
$$
The right side is holomorphic and has modulus below $4+1.02(2.02)<9$ on the disk. By the rule in Section 1 there is exactly one simple zero per factor. If different labels coincide in energy, the separated primary vectors at that energy remain independent. This gives the asserted algebraic counts without assuming stable numerical diagonalization. The other $3NM$ eigenvalues of (2) lie outside the window and are not classified here.

For $-2\le u\le2$, $-4\le d\le1$ define $\mathcal E(u,d)$ to be the fixed point in the disk of
$$
 \Phi(E;u,d)=d+(i+d/20)\lambda(u,E). \tag{12}
$$
From (3), (4), $|\lambda|<2.1$ on these real labels, $|\Phi|<6.2$ and $|\partial_E\Phi|<0.004$. Thus iteration converges, with error at most the last step times $0.004/(1-0.004)$. For changes of labels at fixed $E$, writing $\Delta$ for differences,
$$
 |\Delta\Phi-i\Delta u-\Delta d|
 \le(0.054+0.2\cdot1.054)|\Delta u|+0.105|\Delta d|
 <0.30\|(\Delta u,\Delta d)\|_2
$$
for distinct labels. First vary $u$ and then $d$. Accounting for the change of energy by the contraction bound yields
$$
 0.69\|\Delta(u,d)\|_2\le |\Delta\mathcal E|\le1.31\|\Delta(u,d)\|_2. \tag{13}
$$
In particular the limiting bands cannot cross by changing another momentum to compensate for a difference in transverse label. By (7) an exact finite energy (11) lies within $0.24/(N+1)$ of $\mathcal E(2\cos(a\pi/L),d_m)$, by evaluating (12) at the finite energy and dividing the residual by $1-0.004$.

The leading support is therefore the image of $[-2,2]\times[-4,0]$. Its normalized counting law within the disk is the pushforward of normalized area on $(k,q)\in[0,\pi]^2$ by $\mathcal E(2\cos k,2\cos q-2)$. This follows by the uniform approximation, rank-one interlacing and Riemann sums. At fixed $s>1$ the separated band has the image of $[-2,2]\times\{d_*\}$ as its support and the pushforward of uniform $k$ as its law after normalization by $N$. Its weight at the bulk scale is $1/M$. The two Hausdorff errors are $O(N^{-1}+M^{-1})$ for bulk and $O_s(N^{-1}+s^{-2M})$ for the separated band. The gap bounds in Section 1 follow immediately from (13), using equal $u$ for the upper bound. At $s=1$ the limit of the band is the top boundary of the bulk. Below one, there is no positive transverse branch. The finite crossover (10) is a statement about transverse labels, not an inference of an $M^{-2}$ energy spacing from an $O(N^{-1})$ approximation.

## 6. Range of the construction

The model is designed to admit a rational Schur reduction. The horizontal cubic and its nonreal unmatched second step give a specific exception to a momentum-reflection requirement, not a generic classification. The pole locations and numerical bounds leave room for perturbing the residues within the factorized form. More precisely the argument with the same estimates works for any rational $c$ with simple poles disjoint from those of $g,g^{-1}$, finite value at infinity, $|c|<0.02$, $\operatorname{Im}c>0$ and $|c'|<0.00083$ on the disk. The same is true for a rational $g$ finite and nonzero at infinity with $|g|>1$ on the disk and only simple zeros and poles outside. In this extension use one auxiliary orbital per distinct pole of $F$ with the corresponding residue and identity block as in (2), and require no poles of $c$ in the disk. Noncommutation of both families additionally requires both functions nonconstant. No claim is made for arbitrary hopping, disorder, boundary perturbations that destroy the reduction, topological protection or the high-energy bands. [Prior work and reproduction](README.md).

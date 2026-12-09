# Finite charges in the second shell

In the notation of [the shell argument](shells.md), strict positivity of the exact energy difference holds in the following ranges for integer nuclear charge.

| Electron count $N$ | Sufficient $Z$ |
|---:|---:|
| 3 | 21 |
| 4 | 27 |
| 5 | 55 |
| 6 | 84 |
| 7 | 101 |
| 8 | 167 |
| 9 | 222 |

These are the thresholds of the shell calculation. For three electrons the additional [light-ion argument](screened.md) gives the stronger integer threshold 4, using the [intermediate charges](low-charge.md) from 14 through 20. The argument below bounds the full Hamiltonian, including all orbitals outside the two shells and the continuum.

### A comparison for pairs

In unit-charge coordinates let $L$ span the ten spin orbitals of $1s,2s,2p$. In the antisymmetric two-electron space let $D$ act diagonally on each pair made of these orbitals. Give a pair of core orbitals weight $0.35$, a mixed pair $0.14$, and two second-shell orbitals $0.08$. Extend $D$ by zero outside $\bigwedge^2 L$. The finite matrix

$$D^{-1}-P_L^{(2)} |x-y| P_L^{(2)}$$

is strictly positive on $\bigwedge^2L$. Here the inverse is taken on that space, and the decimals stand for exact fractions. The checker uses rational Schur complements of all its blocks. To see the consequence for the original operator $w=1/|x-y|$, the matrix inequality gives $\|w^{-1/2}D^{1/2}\|\le1$. Its adjoint, applied to $w^{1/2}\psi$, gives $\langle D\rangle_\psi\le\langle w\rangle_\psi$ on the form domain. Write $V=\sum_{i<j}D_{ij}$ and $G=W-V\ge0$.

Let $h$ be the number of holes in the two core spin orbitals, and $x$ the number of electrons outside $L$. The residual internal valence count is $v=j-2+h-x$, where $j$ is the total electron count of this sector. The free kinetic-plus-nuclear energy exceeds $-\sigma_j$ by at least $e_{hx}=3h/8+5x/72$. Indeed, relative to an electron in the second shell the cost of a core vacancy is $3/8$, and the cheapest external orbital is in the third shell. On this occupation sector, $V$ equals the scalar

$$v_{hx}=\tbinom{2-h}{2}\tfrac{35}{100}+(2-h)v\tfrac{14}{100}+\tbinom{v}{2}\tfrac8{100}.$$

All feasible occupation sectors are included. The ground free projection $P$ has $(h,x)=(0,0)$.

### A lower bound with the full complement retained

Put $F_Z=Z(H_0+\sigma_j)+W$. Then $E_j(Z)=-\sigma_j Z^2+Z\inf\operatorname{spec}F_Z$. Let $A=PWP$, $c=v_{00}$, $B=A-cI$ on $P$, and $C=QWP=QGP$, where $Q=1-P$. The replay verifies $B>0$. Cauchy–Schwarz, or completion of the square on $P$, gives $G\ge G P B^{-1}P G$ as quadratic forms. If $s>c$ and $d_{hx}=Ze_{hx}+v_{hx}>s$ for every complementary sector, define

$$R_{hx}=PWQ_{hx}WP,\qquad
 T=B^2-(s-c)B-(s-c)\sum_{(h,x)\ne(0,0)}\frac{R_{hx}}{d_{hx}-s}.$$

Then $T>0$ suffices for $\inf\operatorname{spec}F_Z\ge s$. In fact the Schur complement in the lower comparison, with $D_Q=\sum(d_{hx}-s)Q_{hx}$, has to bound

$$B-C^\ast(D_Q+C B^{-1}C^\ast)^{-1}C
=\left(B^{-1}+B^{-1}C^\ast D_Q^{-1}C B^{-1}\right)^{-1}$$

below by $(s-c)I$. Inverting and multiplying on both sides by $B$ gives precisely $T\ge0$. The identity is finite rank over a bounded inverse of a positive operator and can also be checked by multiplication. Because $H_0+\sigma_j\ge0$, every lower bound on $\inf\operatorname{spec}F_Z$ persists for all larger charges.

For the central sector $N$, the charge-$Z$ free trial vector minimizing $PWP$ has energy $-\sigma_N Z^2+p_NZ$. Optimizing its spatial scale instead gives $-\sigma_N Z^2+p_N Z-p_N^2/(4\sigma_N)$ whenever $Z>p_N/(2\sigma_N)$. The required finite eigenvalues $p_N$ were already given by Friesecke and Goddard. The verification encloses their square roots between rationals. For each requested integer $Z$, the two lower bounds at $N-1,N+1$ and the variational upper bound at $N$ have positive second difference. In each row the last charge in the certificate already works without the scale correction and covers its entire real tail by monotonicity. [First-order energy levels, Tables 15 and 16](https://arxiv.org/html/0807.0628)

### Reconstructing the matrices

The real unnormalized spatial orbitals are $e^{-r}$, $(2-r)e^{-r/2}$ and $x_i e^{-r/2}$, all divided by $\sqrt{\pi}$. Their squared norms are $1,32,32,32,32$. The code uses spin determinants with their actual normalization. The one-body transition densities have angular degrees $0,1,2$. The mean over the unit sphere of a coordinate monomial vanishes for an odd exponent and otherwise equals $\prod(a_i-1)!!/(\sum a_i+1)!!$.

For the two-body kernel $|x-y|$, write $R=\max(r,s)$ and $t=\min(r,s)/R$. The Legendre coefficient of degree $l$ is $R[-t^l/(2l-1)+t^{l+2}/(2l+3)]$. It follows by multiplying the generating function for $1/|x-y|$ by $r^2+s^2-2rs\cos\theta$. Radial integrals split into the two orderings and use finite exponential tails. This includes the identity $\langle1s^2||x-y||1s^2\rangle=35/16$.

For the moments of $W$ and $W^2$, the terms in the square are the same pair twice, two pairs with one common electron and two disjoint pairs. Disjoint terms factor. For a common electron the integral is the product of two Newton multipole potentials integrated against its transition density. A density $e^{-ar}P(r)H_l(\hat x)/\pi$ gives the potential

$$\frac{4H_l(\hat x)}{2l+1}\left[r^{-l-1}\int_0^r s^{2+l}P(s)e^{-as}\,ds+
r^l\int_r^\infty s^{1-l}P(s)e^{-as}\,ds\right].$$

For the squared pair use the transform $2\pi^2/|k|$ of $|x|^{-2}$ in the convention $\widehat f(k)=\int e^{-ikx}f(x)\,dx$. For a monomial $r^mH_l/\pi$ multiplied by $e^{-ar}$ the transform is $(-i)^l |k|^lH_l(\hat k)$ times

$$(-\partial_a)^{m-l}\frac{8a\,2^l(l+1)!}{(|k|^2+a^2)^{l+2}}.$$

This follows from the transform of $e^{-ar}/\pi$ by solid harmonic differentiation. Angular orthogonality leaves one half the integral of the resulting rational function in $u=|k|^2$ over $[0,\infty)$. Partial fractions give rational constants and rational multiples of prime logarithms. In the potential products some separate exponential terms are singular at zero. Multiplying by $r^z$ first gives the common convergent integral by continuation to $z=0$. The replay checks exact cancellation of every pole before using the constant terms of the gamma factors.

To obtain each $R_{hx}$, resolve the outgoing determinant by its occupied internal orbitals. For zero external orbitals use the usual two-body determinant matrix elements. For one external orbital the remaining vector is a signed sum of internal orbitals times Coulomb potentials. Subtract its projections onto the ten internal orbitals. For two external orbitals apply $(1-P_L)\otimes(1-P_L)$ to the active pair after removing the spectators. Expanding this projection gives the same-pair integral, minus the sum of one-orbital contractions, plus the sum of internal pair projections. A two-body interaction produces at most two external orbitals. The checker independently rebuilds $PW^2P$ by the pair expansion and checks the exact entrywise identity $\sum R_{hx}=PW^2P-(PWP)^2$, including every logarithmic coefficient. For up to four electrons it also checks a direct signed-permutation evaluation against the active-subset calculation. Reflection parities and spin counts give exact zero off the retained blocks.

Prime logarithms are bounded by rational series for $2\,\operatorname{atanh}((u-1)/(u+1))$, after reduction to $1\le u\le2$. All matrix tests use exact rational pivots. An entry rounded with error at most $10^{-16}$ contributes at most $d\,10^{-16}$ to the spectral norm of an error matrix of size $d$. These errors are subtracted in the positive-definiteness tests. [Replay](verify.py) · [Rational slope witnesses](slopes.json)

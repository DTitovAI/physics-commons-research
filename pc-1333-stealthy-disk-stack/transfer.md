# Exact reduction below the next diffraction threshold

Use the setting of [proof.md](proof.md). In addition to a row placed at offset zero or half a period allow a third symbol for vacuum. Index the cells $I_n=[nh,(n+1)h]$. Work in the frame before global translations and rotations. A translation in $x$ only changes the origin of the Fourier series, and in $y$ we measure from a cell boundary.

## 1. Maxwell equation and two initial values

The scalar out-of-plane magnetic field satisfies $-\nabla\cdot((1+d\chi)\nabla u)=k^2 u$ weakly, with the electric field obtained by taking the rotated gradient times inverse permittivity and the time-harmonic factor. This is the exact source-free TE equation for scalar permittivity and constant permeability. Expand in $e^{i(p+2\pi m/a)x}$, $m\in\mathbb Z$, at fixed quasi-momentum $p=ks$. Take the mean over one horizontal period in Parseval. Write $D_m=p+2\pi m/a$, $e_0$ for order zero and $Q$ for the other orders. We denote the Fourier multiplication matrix of the disk indicator by $\chi$ as well. It is a contraction on $\ell^2$, real symmetric because each horizontal section is even about the chosen origin. The equation reads
$$
 -[(1+d\chi)u']'+D(1+d\chi)Du=k^2u .
$$
The derivative is in $y$. Write $Z=(v,b)=(u_0,[(1+d\chi)u']_0/k)$ and $Y=(u'/k,Du/k)$. The use of flux as second coordinate avoids differentiating interfaces. For nonzero $m$ put
$$
 \alpha_m=(D_m^2-k^2)^{1/2},\qquad
 R_m(y)=e^{-\alpha_m |y|}/(2\alpha_m).
$$
They have positive decay uniformly for small $k$, $|s|\le1$. Define $E Z=(b e_0, s v e_0)$, $A_s=\left(\begin{smallmatrix}0&1\\s^2-1&0\end{smallmatrix}\right)$ and $B_s(F)=(-(F_1)_0,s(F_2)_0)$. Then
$$
 Y=EZ+d\,\mathcal K\chi Y,\qquad
 Z'=k(A_s Z+d B_s\chi Y),                                    \tag{2}
$$
where $\chi$ acts on both components. On order zero $\mathcal K F=(-F_1,0)$. On each other order, using convolution,
$$
 \mathcal K_m=
 \begin{pmatrix}
 \partial R_m\partial&-\partial R_m D_m\\
 D_m R_m\partial&-D_m^2R_m
 \end{pmatrix}.
$$
Indeed the closed field is $u_m=kd R_m(\partial(\chi Y_1)_m-D_m(\chi Y_2)_m)$. Its only homogeneous alternative on the entire line growing more slowly than $e^{\alpha_m|y|}$ at both ends is zero. Here $\partial R_m\partial$ includes the contact term $-\delta_0$. Conversely (2) reconstructs a weak local $H^1$ solution for $k>0$. Here $u_0=v$, and the formula for $u_m$ gives both derivatives in local $L^2$ and summable squared $H^1$ norms after removal of the horizontal phase. In particular $b$ is locally absolutely continuous by its equation. There are no omitted modes supported on disk boundaries.

## 2. Uniform inversion and locality

At a section $y_0$ give functions the norm of $L^2(dy)$ after multiplication by $e^{-\sigma|y-y_0|}$, using $\ell^2$ for orders. Fix $0<\sigma_1<\sigma_2$ much smaller than the infimum of $\alpha_m$. The operator $\mathcal K$ has a common finite bound for either weight. Indeed away from the contact term its kernels are bounded by $C|m|e^{-c|m||y|}$ for $m\ne0$. The weight ratio costs at most $e^{\sigma|y|}$ on a displacement $y$. Apply Young's inequality per mode with a uniform $L^1$ bound, then sum squares. The anchored primitive $J F(y)=\int_{y_0}^y F(t)\,dt$ has norm at most $1/\sigma$ by the one-sided exponential convolution on each half-line. Thus solve
$$
 Y=(I-d\mathcal K\chi)^{-1} E Z,\qquad
 Z=Z_0+kJ(A_s Z+d B_s\chi Y)                                \tag{3}
$$
by successive norm-convergent inversions for $|d|,|k|$ small independent of the stack and section. The constant function $Z_0$ is the prescribed value at the section. The two weighted solutions coincide by inclusion and uniqueness. The same spaces at any two finite sections have equivalent norms, so reanchoring gives exact composition of transfers $T_\omega(y_2,y_1)$.

Local evaluation of $Z$ follows from the integral in (3), with norm bounded on any one adjoining cell. Thus the one-cell transfer $M(\omega)=T_\omega(h,0)$ and its inverse are $I+O(k)$, real for real parameters. All bounds hold on smaller complex neighborhoods in $k,d$ as well. Use the positive-real-part square root continued from $k=0$ for each closed order. The same kernel domination works, and analyticity in operator norm follows by Cauchy estimates on a slightly larger disk, first on finite-mode tests and then by the uniform bounds. In particular all later Taylor remainders can be taken uniform in $s$ and in the aspect interval. For variation in aspect, change the cell coordinate to $y/h$ and the horizontal one to $x/a$. Multiplication by the disk then varies strongly by dominated convergence, and the convolution operators vary strongly by the kernel bounds. The Neumann series give continuity of the transfer, including under combined variation with the stack, by the locality estimate below.

If two stacks agree on cells around the section out to distance $l$ in physical length, the difference in (3) has forcing from $(\chi-\tilde\chi)Y$. Its $\sigma_2$ norm is bounded by $2e^{-(\sigma_2-\sigma_1)l}\|Y\|_{\sigma_1}$. The bounded inverses control the differences of $Y,Z$ in that weight. Integrating the derivative over one cell gives for agreement on indices $-j,\ldots,j$
$$
 \|M(\omega)-M(\tilde\omega)\|\le C |k| e^{-\delta j}          \tag{4}
$$
with $\delta>0$ independent of small $k,d$. There is no assumption that successive transfer matrices are independent.

## 3. Leads and power

Let the stack be vacuum outside cells $0,\ldots,N-1$. The solutions of (3) have only decaying closed modes in either lead. Conversely a physical scattering solution with finite incoming and outgoing amplitudes and decaying closed modes lies in the weighted class, hence is covered. For two solutions the bilinear Wronskian
$$
 \langle u,(1+d\chi)\tilde u'\rangle
 -\langle (1+d\chi)u',\tilde u\rangle
$$
uses the transpose pairing in the real Fourier matrices, extended bilinearly to complex inputs. It is constant by the weak equation. To verify this, test each solution against the other times a smooth compact longitudinal cutoff and subtract. This is valid by local $H^1$ approximation in the order basis, with coefficient symmetry and diagonal $D$. In either vacuum lead the closed modes give zero because both solutions have the same decaying logarithmic derivative in each closed order. The remaining expression is $k(v\tilde b-b\tilde v)$. Thus the finite-slab transfer $T=T_\omega(Nh,0)$ has determinant one. The zero channel propagates with normal wavenumber $k\tau$, $\tau=\sqrt{1-s^2}>0$. Matching incident plus reflected to transmitted data in the basis $(1,\pm i\tau)$ gives
$$
 \mathcal T_N=\frac4{\|P T P^{-1}\|_F^2+2},
 \qquad P=\operatorname{diag}(1,1/\tau).                      \tag{5}
$$
Indeed in the scaled basis the transmission denominator in modulus squared is one fourth of $(T'_{11}+T'_{22})^2+(T'_{12}-T'_{21})^2$ for $T'=PTP^{-1}$. It cannot vanish. Both leads have the same impedance. There is no other propagating order and the reflected fraction is $1-\mathcal T_N$.

## 4. Comparing finite and infinite stacks

For every stack normalize $M$ to $A=M/\sqrt{\det M}$ using the branch near one. This gives an $SL(2,\mathbb R)$ cocycle at real parameters over the left shift. Write $A_\omega(j,i)$ for its product from cell boundary $i$ to $j$, with inverses for reverse travel. It equals the physical transfer on a whole finite slab by the preceding determinant identity. Individual factors and their inverses have norm at most $B=1+C|k|$. Shrink the parameter range so $B^2 e^{-\delta}<1$ also on a complex neighborhood. For stacks agreeing on the nonnegative coordinates,
$$
 H^s_{\omega,\eta}=\lim_{n\to\infty} A_\eta(0,n) A_\omega(n,0)
$$
exists uniformly. The difference between successive approximants is bounded by $C |k| B^{2n+1} e^{-\delta n}$ by (4). For agreement on nonpositive coordinates there is the analogous limit $H^u$ with $n\to-\infty$. Both limits are continuous, invertible, and holomorphic in $k,d$ by uniform convergence. Composition and shift equivariance follow by cancelling finite products. This verifies the local holonomy requirements in [Backes, Brown and Butler, Definition 2.1](https://arxiv.org/abs/1507.08978). The same limits exist for eventual agreement, by peeling off finitely many factors.

If any two sequences agree in the slab, use an intermediate sequence with the first one's past and the second one's future. For stacks sharing the future from 0 the transfer ratio on the input side is uniformly bounded by the finite stable approximants and their inverses. For stacks sharing the past through $N-1$ the ratio on the output side is uniformly bounded by the backward approximants at $N-1$ and one more bounded common-index step (the matrices there need not coincide). Hence the norms of their products from 0 to $N$ differ by at most a constant factor in either direction, uniform in $N$. This comparison includes changing both infinite tails to vacuum. It also proves convergence to the constant periodic transfer law for long one-symbol samples at the level of growth exponents, independently of lead phases.

# Concentration on pairs of disks

This proves the upper estimates and failure below the critical exponent in the [threshold theorem](proof.md). We need small signed levels on both sides of zero, for the same boost, even when zero modes are present. The trial is built on the output side of the operator as in [#14187, B3–B4](https://github.com/DTitovAI/physics-commons-research/blob/820184cf4a9d2357197334e9f2cb06bc41eee2e4/pc-976-fill/boosts.md). The new step is a second length scale. It permits logarithmic interpolation at low Dirichlet cost.

## 1. Local inverse estimate

Work first on one lift. Write $A=F^\#$ and $P$ for projection onto $\ker F$. In a fixed oriented isothermal chart $g=e^{2\lambda}|dx|^2$ with $\lambda(0)=0$, take the chiral spin frame. Then
$$
 F=e^{-3\lambda/2}D_0 e^{\lambda/2}+V,\qquad
 D_0=\sum c_a\partial_a,\qquad
 E_0(z)=-\frac{c(z)}{2\pi |z|^2}.
$$
Here $V$ is smooth of order zero. The intrinsic formula follows by inserting $e^{-\lambda}\partial_a$ into the spin connection, which adds $e^{-\lambda}c(d\lambda)/2$ to $e^{-\lambda}D_0$. The kernel is $D_0$ applied to $-(2\pi)^{-1}\log |z|$, so $D_0 E_0=\delta_0 I$.

For $g_0$ supported near the center, set $Tg_0=\chi e^{-\lambda/2} E_0*(e^{3\lambda/2}g_0)$ with the scalar prefactor outside convolution and fixed cutoff equal to one on a larger neighborhood. Extend by zero. Take a fixed finite number of disjoint such charts and sum the local formulas, using the local part of the input in each. By Young's inequality with $1+1/2=7/8+5/8$ and the truncated kernel in $L^{8/5}$,
$$
 \|Tg_0\|_2+\|F T g_0-g_0\|_2\le C\|g_0\|_{8/7}.
$$
Indeed only the smooth potential and derivative of the cutoff contribute to the second term. Also $\|Ag_0\|_2\le C\|g_0\|_{8/7}$ by the elliptic estimate into $W^{1,8/7}$ and Sobolev embedding. Applying $A$ to $FTg_0$ gives
$$
 |\langle g_0,(A-T)g_0\rangle|
 \le \|Pg_0\|_2\|Tg_0\|_2+\|Ag_0\|_2\|F T g_0-g_0\|_2
 \le C\|g_0\|_{8/7}^2. \tag{9}
$$
The finite kernel is smooth. This controls the lower-order terms and all interactions between different charts. No exact orthogonality has been used yet.

## 2. Opposite signs from identical support sets

Let $r\downarrow0$, $d=r^{3/4}$, and take two disks in each chart of radius $r$ centered at $0$ and $de_1$. Use a fixed smooth nonnegative bump $\eta$ supported in the open unit disk with integral $a>0$. Choose a constant unit plus spinor $w$ and set, for $\epsilon=\pm1$,
$$
 g_i^\epsilon(x)=r^{-1}\eta(x/r)w
 -\epsilon\,r^{-1}\eta((x-de_1)/r)c_1w .
$$
The second part has minus chirality. Write $g_c^\epsilon=\sum_i c_i' g_i^\epsilon$ with coefficient vector $c'$. Its $L^2$ norm is comparable to $|c'|$ and its $L^{8/7}$ norm is $O(r^{3/4}|c'|)$. Each same-chirality pairing for $T$ vanishes exactly. In the cross term from the second disk to the first,
$$
 E_0(-de_1)(-\epsilon c_1 w)=\frac{\epsilon}{2\pi d}w .
$$
The reverse term gives the same number after pairing. The relative errors from the kernel and scalar metric factors are $O(r/d+d)$, since $|\partial E_0|=O(d^{-2})$ there. Hence by (9),
$$
 \langle g_c^\epsilon,A g_c^\epsilon\rangle
   =\epsilon\frac{a^2}{\pi}\frac{r^2}{d}|c'|^2
       + O(r^{3/2}|c'|^2).
 \tag{10}
$$
Here $r^2/d=r^{5/4}$, larger in order than the error. Thus both signs are uniform, with the same disk pattern across all lifts.

Fix an integer $M$ large enough to cover each of the four slots on either side of zero on every lift, using the counts in §3 of the threshold theorem. Take at least $M+\max_\sigma\dim\ker F^\sigma$ charts and impose $g_c^\epsilon\perp\ker F$ separately for each lift and sign. At least $M$ dimensions remain in each case. This gives $FAg_c^\epsilon=g_c^\epsilon$ exactly and preserves (10). Only the rapidity must be common.

## 3. Cost and counting

Put $T_0=\log(1/r)$ and $L=2T_0$. Prescribe $-L$ on each first disk and $+L$ on each second disk. Cut the values to zero by radius $d/4$ around the respective centers. Use a fixed smooth cutoff $\xi$ equal to one up to zero and zero from one, applied to $\log(\rho/r)/\log(d/(4r))$ for radial distance $\rho$. Extend constantly at the centers. The outer disks are disjoint for small $r$. Subtract the common area mean, of size $O(Ld^2)$, obtaining a smooth $f_r$. By the two-dimensional invariance of Dirichlet energy,
$$
 \|df_r\|_2^2\le C\frac{L^2}{\log(d/(4r))}\le C_0 T_0 .
 \tag{11}
$$
This follows directly from integrating $2\pi L^2|\xi'|^2\,d\rho/(\rho\log^2(d/(4r)))$ on each annulus. For $1\le p<2$ the support of the derivative gives $\|df_r\|_p\le C_p d^{2/p-1}\sqrt{T_0}\to0$, and Poincaré controls the mean-zero function.

With $G=G_{f_r}$ take $\phi=GAg_c^\epsilon$. By (1)
$$
 F_{f_r}\phi=G^{-1}g_c^\epsilon,\qquad
 \|F_{f_r}\phi\|_2^2\le C e^{-L}|c'|^2,\qquad
 \epsilon\langle\phi,F_{f_r}\phi\rangle\ge c r^{5/4}|c'|^2 .
$$
The common mean shift costs only a bounded factor. Therefore the quotient of the squared norm by the positive signed form is at most $t=C r^{3/4}$. If fewer than $M$ eigenvalues of $\epsilon F_{f_r}$ lie in $(0,t]$, choose a nonzero trial orthogonal to their eigenspaces. On the remaining spectrum $\lambda^2-t\lambda$ is positive away from zero, contradicting the quotient since the signed form is positive. This proves simultaneous smallness of the four slots. The argument never boosts a small error term of uncontrolled support.

In particular $s,u_j=O(r^{3/4})$, so $t_j=O(r^{3/4})$ for the earlier readings and $q_j=O(r^{3/2})$ by (3). This gives the asserted subcritical collapse for any fixed positive budget. For the critical upper bound take $T_0=B^2/C_0$ for large $B$, increasing $C_0$ if necessary. Bounded $B\ge1$ can be absorbed in the prefactor using $f=0$. For any fixed $p>2$ freeze one sufficiently small pair size instead. Scale the same signed plateaus linearly with $B$ so that $\|df\|_p=B$. After subtracting the mean both favorable exponents are still at least half their original magnitude, by choosing the initial disks small. Equation (10) is fixed and counting gives the upper bound $C_p e^{-c_p B}$. This proves all upper estimates.

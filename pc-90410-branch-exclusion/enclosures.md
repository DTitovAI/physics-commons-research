# Reproducing the continuum exclusions

This note supplies the box estimates for [the proof](proof.md). All derivatives in the spectral variable are complex derivatives. Transposes in the analytic identities are bilinear. Norms are Hermitian. All comparisons used for certification must succeed strictly, except for exact rational set inclusions. The top-level entry is [check.py](check.py) with Python assertions enabled.

## Trial columns and residuals

In each sector let $k=3-m$. Use the moment map $E^t$ from the main proof and the parity operator $J$. At a center $(g_0,t_0)$ choose trial columns $U_0$ with exact moments $I_k$ and homogeneous Neumann data. In [boxes.py](boxes.py), each angular channel $m\le\ell\le L$ uses the $N$ radial polynomials
$$
 r^{\ell+2j}-\frac{\ell+2j}{\ell+2j+2}r^{\ell+2j+2},\qquad j=0,\ldots,N-1 .
$$
Their derivatives vanish at 1. For $\ell\le2$ divide the first column by its positive solid moment. Subtract multiples of this new column to give all remaining vectors zero moment. Orthonormalize the free vectors separately in each channel by Gram-Schmidt. These are operations on exact polynomials enclosed with balls. The constrained columns need not be orthogonal to the free columns. Use the constrained vectors plus any linear combinations of the free ones, with numerical coefficients proposed by a Galerkin solve. Thus no numerical solve is required to enforce the boundary conditions or the moments.

For the monomial coordinates in channel $\ell$, the Gram matrix $G_{ij}=1/(2\ell+2i+2j+3)$ factors as $H^t H$ with $H$ upper triangular. Multiplication by $H$ converts to orthonormal coordinates. The solid vector is the first unit vector there. The Laplacian with the minus sign lowers the index $j$ by one with coefficient $-2j(2\ell+2j+1)$. The phased multiplication $Z$ raises the angular channel at the same radial index or lowers the channel while raising the radial index by one. The coefficients are $a_\ell$ and $-a_{\ell-1}$ respectively, with no downward term at $m$. Retain output through angular channel $L+1$ and radial index $N+1$. This computes **full** polynomial residuals, not projections back to the trial space. The high-mode contribution of the exact solution is bounded next.

## A box around a trial point

Let $T_0=A+g_0Z-t_0$. For column $i$ take upper bounds
$$
 r_i=\|QT_0 U_{0,i}\|,\quad q_i=\|QU_{0,i}\|,\quad h_i=\|QZ U_{0,i}\|.
$$
The box has real gradient radius $G$ and real and imaginary spectral radii $X,Y$. Set
$$
 B=\sqrt{X^2+Y^2},\quad \kappa=20-\operatorname{Re}t_0-X,\quad
 R_i=r_i+Gh_i+Bq_i,\qquad p_i=R_i/\kappa.
$$
Here $\kappa>0$. At the actual parameters, write $U=U_0+e$. Then $Qe=e$ and $QTe=-QTU_0$. The complementary inverse gives $\|e_i\|\le p_i$ throughout the box.

The approximation to $D$ is
$$
 U_0^tJT_0U_0+(g-g_0)U_0^tJZU_0-(t-t_0)U_0^tJU_0.
$$
Its error in entry $ij$ is at most $R_i p_j$. Indeed $U^tJTe=0$ by symmetry and the exact moments, so the difference between the trial and exact forms is $e^tJTe$. Use $QTe=-QTU_0$ and $JQ=QJ$. For $D_t,D_g$ insert $U_0$ in the derivative identities. The resulting errors are bounded respectively by
$$
 p_i q_j+q_i p_j+p_i p_j,\qquad
 p_i h_j+h_i p_j+p_i p_j .
$$
For the last bound $JZ$ is symmetric and $\|Z\|\le1$. Each complex error disk is enlarged to a square. Real error intervals for a real computation would not by themselves justify using the bounds off the real axis.

For boxes requiring second derivatives put $V=U_t$. This has zero moments and $QTV=QU$. For arbitrary zero-moment trials $V_0$, define
$$
 s_i=\|Q(T_0 V_{0,i}-U_{0,i})\|,\quad v_i=\|V_{0,i}\|,\quad
 z_i=\big(s_i+(B+G)v_i+p_i\big)/\kappa .
$$
Thus $\|V_i-V_{0,i}\|\le z_i$. Approximate
$$
 D_{tt}=-V^tJU-U^tJV,\qquad D_{gt}=V^tJZU+U^tJZV
$$
with the two trials. The error bound for each is
$$
 z_i(b_j+p_j)+v_i p_j+z_j(b_i+p_i)+v_j p_i
$$
with $b=q$ for the first, $b=h$ for the second. This follows by first changing $V$ at exact $U$, then changing $U$ at trial $V_0$. Determinants and derivatives are evaluated with the product rule on permutations.

## Exclusions and isolated roots

A box is excluded if $d$ or $d_t$ avoids zero. To test nonsingularity one can also multiply the interval matrix from the left by a fixed approximate inverse of its midpoint and verify strict row diagonal dominance. On difficult boxes a fixed change of columns $C$ is proposed by a singular value decomposition and checked for nonsingularity with ball arithmetic. Use $C^tDC$ with norms bounded by $|C|^t$ applied to the column bounds, where the absolute value is entrywise. The moments of both exact and trial columns become $C$, hence the same error equations hold. The determinant and its derivative acquire the same nonzero constant factor. The transformation is held fixed across the box.

For each listed center $a=(g_0,t_0)$ take radius $h=1/128$ in all three real coordinates. Use $F=(d,d_t)^t$ and
$$
 F'=\begin{pmatrix}d_g&d_t\\ d_{gt}&d_{tt}\end{pmatrix}.
$$
The program encloses $F'$ on the entire rectangle, excludes zero in $d_g$ and $d_{tt}$, and uses a real nonsingular diagonal $C$ made from reciprocals of the real diagonal midpoints. For $r=h$ and $r=10^{-7}$ it verifies
$$
 |(CF(a))_i|+r\sum_j |(I-CF')_{ij}|<r
$$
using the full derivative enclosures and a separate center enclosure. On the real square the map $u\mapsto u-CF(u)$ is a contraction into itself, so there is a real zero in the smaller square. No other zero occurs even with complex $t$ in the larger rectangle. Indeed integrate the derivative on the segment between two putative zeros and use the strict row norm bound in the maximum of $|\Delta g|,|\Delta t|$. This uniqueness argument does not require the complex rectangle to map into itself.

## Coverage and arithmetic

For each $m=0,1,2$ cover $0\le g\le240$, $x=\operatorname{Re}t\le37/2$ from the lower endpoints in Section 1. Cover $y=0$ separately, and $0\le y\le240$ with the stronger nonreal lower endpoints for $x$. Conjugation supplies $y<0$. The upper-half-plane jobs split the **real** gradient into 6, 3 and 1 equal intervals respectively. There are 13 initial boxes in total. Reject boxes above $y=g$ or account for them by containment in a certified root neighborhood in the same sector. Otherwise use the tests above, adapt the trial size or bisect a longest side with exact rational endpoints. Discarding a parent by bisection always inserts both children, including their common face. A small undecided box causes an exception. The loop stops successfully only with an empty stack.

Polynomial data are set up at 760 bits for the trial columns and 350 bits for the large-gradient form in [trap.py](trap.py). The remaining ball operations use 144 bits. Floating-point proposals are inputs to verified inequalities, never spectral certificates. The [recorded run](checks.txt) visited 109591 nodes and terminated with 54802 leaves across all jobs. These counts obey the binary-tree identity and are informative only. The reproducible test is successful exhaustion and certification of all four roots. Different proposal libraries or parallel scheduling can affect subdivisions or output order.

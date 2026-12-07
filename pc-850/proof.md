# A finite Fourier obstruction for the excess of two-band Chern models

In the notation of [PC-850](https://github.com/OpenRSI-Foundation/physics-commons/issues/18), I obtain
$$
\boxed{\displaystyle \liminf_{r\downarrow0} T^*_2(r)/r \ \ge\ \frac{1603}{3200\pi}} .
$$
This improves the lower endpoint $1/(2\pi)$ by a factor $1603/1600$. The upper endpoint $31/192$ is unchanged here. More generally the bound $2/(\pi d^2)$ admits a strictly positive, explicit correction at every fixed finite $d\ge2$. The exact slope remains open in this work.

The main input is [M. C. Erganiş, *Ideal quantum geometry versus band gap in finite range Chern bands with orbitals at the same position*, v4](https://zenodo.org/records/24720415/files/main.pdf), especially Proposition C.8 and Corollary C.10. The step developed here is to keep the entire distributional field produced by the single bubble. Its nonconstant Fourier modes must pay a positive cost, because multiplication by the limiting longitudinal profile must cancel every exterior frequency. We use the bubble statement directly to control possible additional zeros of that profile.

## 1. Setting and cited compactness input

Take any sequence of the prescribed real three-component trigonometric polynomials $h_j$, of bandwidth $D=[-d,d]^2\cap\mathbb Z^2$, normalized by $\max|h_j|=1$, with gap ratios $r_j=\min |h_j|\to0$. Write $n_j=h_j/|h_j|$, $|\deg n_j|=1$, and $T_j=(8\pi)^{-1}\int|\nabla n_j|^2-1$. Pass to a subsequence on which $T_j/r_j$ tends to its liminf, assumed finite. All unnormalized spatial integrals below are on the $2\pi$-periodic torus with area $4\pi^2$, unless restricted explicitly.

Write $z=x+iy$, $\partial_z=(\partial_x-i\partial_y)/2$ and $w=(n_1+i n_2)/(1+n_3)$. Use the sign of the spherical area form for which the signed Jacobian $J$ is $4(|\partial_{\bar z}w|^2-|\partial_z w|^2)/(1+|w|^2)^2$, and reflect $y$ as needed so that $\int J=4\pi$. Thus
$$
\tfrac12|\nabla n|^2-J=8\frac{|\partial_z w|^2}{(1+|w|^2)^2},\qquad
T=\frac2\pi\int\frac{|\partial_z w|^2}{(1+|w|^2)^2}. \tag{1}
$$
At a chart pole use the smooth energy density on the left.

Apply the cited Corollary C.10 in the fixed limiting frame, translating the limiting center to zero. On a further subsequence,
* $h_j\to f e_3$ smoothly, with $0\le f\le1$, $\max f=1$, $f(0)=0$ and $\mathrm{Hess}\,f(0)=aI$, $0<a\le d^2/2$. The upper bound is also Bernstein's inequality on $2f-1$.
* For $c_j\to0$ and $\lambda_j\to0^+$ the maps $n_j(c_j+\lambda_j\xi)$ converge in $C^1$ on each compact set of the plane, as sphere-valued maps, to the degree-one profile with coordinate $1/(\bar\mu\bar\xi)$, $\mu\ne0$.
* $r_j\le |h_j(c_j)|=(a/(2|\mu|^2)+o(1))\lambda_j^2$.

These transformations preserve the frequency box. In particular $T_j=O(\lambda_j^2)$. We may take $T_j/\lambda_j^2\to L$. The real analytic function $f$ is positive almost everywhere, hence $n_j\to e_3$ almost everywhere.

## 2. A derivative with exactly one point mass

Fix a small open cap about the south pole and a globally smooth complex function $v$ on the sphere equal to $w$ outside the cap and zero near the pole, using a smooth cutoff. Write $v_j=v(n_j)$. Choose a fixed $R$ so large that the limiting profile maps the open disk of radius $R$ over the closed cap, with the boundary image a positive distance from it. For large $j$ each point of the cap has exactly one preimage in $D_j=c_j+\lambda_j\{|\xi|<R\}$, with positive sign. This follows from $C^1$ stability of the embedding on the closed disk and invariance of the degree relative to its boundary. Equivalently one can use the cap argument of Proposition C.8, Step 2.

Let $X_j$ be the preimage of the open cap outside $D_j$. Its signed Jacobian integral vanishes: for almost every point of the cap the signed count on the full torus is one, already accounted for in the disk. The area formula and (1) give
$$
\int_{X_j}|\nabla n_j|^2\le8\pi T_j,\qquad |X_j|\longrightarrow0 .
$$
Consequently $\mathbf1_{X_j}\partial_z v_j/\lambda_j$ is bounded in $L^2$ and converges weakly to zero. On the rest outside the disk, the field $\partial_z w_j/[\lambda_j(1+|w_j|^2)]$, extended by zero, has squared norm at most $\pi T_j/(2\lambda_j^2)$. Undoing its denominator on that set does not change its weak limit: the multiplying factor is uniformly bounded and tends to one almost everywhere, hence converges strongly on each fixed $L^2$ test function. Passing to a subsequence gives
$$
\mathbf1_{D_j^c}\partial_z v_j/\lambda_j\rightharpoonup g\text{ in }L^2,
\qquad \int |g|^2\le\pi L/2. \tag{2}
$$

On the disk the rescaled $C^1$ bound makes $\partial_z v_j/\lambda_j$ of order $O(\lambda_j^{-2})$, so its $L^1$ norm there stays bounded. Its total mass there tends to
$$
\lim_j\frac{i}{2\lambda_j}\oint_{\partial D_j}v_j\,d\bar z
=\frac i2\oint_{|\xi|=R}\frac{d\bar\xi}{\bar\mu\bar\xi}
=\frac{\pi}{\bar\mu}
$$
with counterclockwise boundaries. The disk shrinks to zero. Therefore, putting $m_j$ equal to the spatial average of $v_j$,
$$
W_j=(v_j-m_j)/\lambda_j,\qquad
\partial_z W_j\ \longrightarrow\ g+(\pi/\bar\mu)\delta_0
\quad\text{in distributions}. \tag{3}
$$
In particular $g_0=\mathrm{avg}(g)=-1/(4\pi\bar\mu)$. The zero-mean $W_j$ converge in distributions to the unique zero-mean $W$ with derivative (3). Indeed on nonzero frequencies invert the multiplier $i(k_x-i k_y)/2$, which preserves smoothness of test functions. Moreover $W$ is locally integrable. Subtract a cutoff of $1/(\bar\mu\bar z)$ equal to this singularity near zero. The remainder has $\partial_z$ in $L^2$ by the distributional Cauchy identity and thus is in $H^1$ by Fourier series.

## 3. The limiting bandwidth constraint

The key assertion is that **$fW$ has Fourier support in $D$**. To see this let $\Phi(w)=2w/(1-|w|^2)$ near zero, regarded as a smooth real map on two coordinates. Since $v_j$ is bounded and tends to zero almost everywhere, $m_j\to0$. On any compact subset of $\{f>0\}$, eventually $v_j=w_j\to0$ in $C^\infty$ and $h_{1,j}+ih_{2,j}=h_{3,j}\Phi(v_j)$. Consequently
$$
\frac{h_{1,j}+i h_{2,j}-\Phi(m_j)h_{3,j}}{\lambda_j}
=h_{3,j}\int_0^1 D\Phi(m_j+t(v_j-m_j))\,dt\ W_j
\ \longrightarrow\ 2fW
$$
there in distributions. Here the real matrix multiplier converges in $C^\infty$ on compact sets to $2fI$. The left side belongs globally to the same finite-dimensional polynomial space. Distributional convergence on a single open patch implies coefficient convergence: test against each conjugate basis function times a smooth cutoff positive on a smaller open patch, whose Gram matrix is invertible by uniqueness of trigonometric polynomials. The resulting global polynomial equals $2fW$ throughout $\{f>0\}$ and therefore almost everywhere. Both are locally integrable, so equality is global as distributions. This argument allows other isolated zeros or zero curves of $f$.

## 4. Cauchy equations and a norm bound

Use Fourier coefficients with the spatial average convention. Put $e=g/g_0-1$ and $E=\sum_k|\widehat e_k|^2$, so $\widehat e_0=0$. From (2), (3), Parseval and the gap estimate,
$$
\lim_j T_j/r_j\ \ge\ \frac{2|\mu|^2}{a}L
\ \ge\ \frac{1+E}{\pi a}. \tag{4}
$$
Indeed $\int|g|^2=(1+E)/(4|\mu|^2)$. For $k\ne0$ and $z_k=k_x-i k_y$, equation (3) gives $\widehat W_k=2g_0(\widehat e_k-1)/(i z_k)$. The vanishing coefficients of $fW$ for $m\notin D$ say
$$
(C\widehat f)_m:=\sum_{n\in D}\frac{\widehat f_n}{z_m-z_n}
=\sum_{n\in D}\widehat f_n\,\frac{\widehat e_{m-n}}{z_{m-n}}. \tag{5}
$$

Let $P$ select frequencies in $D$, $Q=I-P$, $F$ denote multiplication by $f$ in Fourier coordinates, and $\Lambda$ the diagonal multiplier $1/z_k$, set to zero at zero. The right side is $Q F\Lambda\widehat e$. Because $0\le F\le I$ and $\Lambda\Lambda^*\le P+(d+1)^{-2}Q$, putting $B=QFQ$ on the exterior and $b=1-(d+1)^{-2}$ gives
$$
QF\Lambda\Lambda^* FQ\ \le\ QF^2Q-bB^2\ \le\ B-bB^2\ \le\ (4b)^{-1}I .
$$
The last inequality is a completed square. Thus for **any** finite set $S$ of exterior rows,
$$
E\ \ge\ 4b\,\|C_S\widehat f\|_2^2. \tag{6}
$$

For example take $M=(2d+1)^2$ and $S=\{(d+j,0):1\le j\le M\}$. The square matrix $C_S$ is invertible by the Cauchy determinant, or because the numerator of the rational function in (5) has degree at most $M-1$ and cannot have $M$ distinct exterior zeros unless all residues vanish. Since $\max f=1$, $\|\widehat f\|_2^2\ge1/M$. Inserting (6) into (4) yields the explicit finite-range improvement
$$
\liminf_{r\downarrow0}\frac{T_d^*(r)}r
\ \ge\ \frac{2}{\pi d^2}\left(1+\frac{4b}{M\|C_S^{-1}\|_F^2}\right).
$$
Here and below the sequence result passes to the infimum by choosing maps within $o(r)$ of it along a sequence realizing the liminf. The correction can be very small and no uniform relative gap as $d\to\infty$ is claimed.

## 5. Range two, a six-dimensional rational certificate

Use $d=2$, $4b=32/9$, and all 144 rows in $S=([-6,6]^2\cap\mathbb Z^2)\setminus D$. For bounding the right side of (6) from below one may replace $f$ by its square-symmetry average. A quarter turn multiplies the Cauchy sum at the transformed row by a unit phase. For reflection across the horizontal axis, the transformed sum at the reflected row is $\sum_n\widehat f_n/(\bar z_m-\bar z_n)=-\overline{(C\widehat f)_{-m}}$ by reality. Thus the squared norm on this row set is invariant and convexity gives the assertion. The averaged polynomial retains $0\le f\le1$, $f(0)=0$ and the same $a$, which is all that will be used. No symmetry of the original Hamiltonians is required.

Write $u$ for the six real Fourier coefficients **per frequency** on the orbits classified by sorted absolute coordinates $(0,0),(0,1),(0,2),(1,1),(1,2),(2,2)$. Write $D_0$ for the incidence matrix expanding them to 25 coefficients. Let $M_0$ stack the real and imaginary parts of $C_S D_0$ and put $G=M_0^\top M_0$. Define the six rows of $H$ by applying the following functionals to the averaged polynomial, in order:
$$
f(0,0),\quad \partial_{xx}f(0,0),\quad f(\pi,0),\quad
f(t,t),\quad f(\pi/2,\pi),\quad f(\pi,\pi),\qquad \cos t=5/12.
$$
These rows are rational by sign symmetry and the double-angle formula. Choose the test vector
$$
w=(7/16,1/8,-3/32,0,-1/16,-1/64)^\top,\quad
H^\top\eta=Gw,\qquad c=w^\top Gw.
$$
The indices of $\eta$ start at zero. The exact calculation in [verify.py](verify.py) gives $\eta_2,\eta_4,\eta_5>0$, $\eta_3<0$ and
$$
1+\tfrac{32}{9}(2\eta_1 a+2\eta_3-c)-\tfrac{1603}{3200}a>0
\quad\text{at both }a=0\text{ and }a=2.
$$
For transparency, $10^9\eta$ has componentwise floors $(16245610,4886293,1727829,-9244180,477972,102271)$ and $\lfloor10^9c\rfloor=528517$. Only the displayed signs and endpoint inequalities are needed.

Now $u^\top G u\ge2\eta^\top Hu-c\ge2\eta_1 a+2\eta_3-c$ by the squared norm of $M_0(u-w)$ and the pointwise bounds on $f$. The chosen $w$ need not be a feasible profile. The affine inequality holds throughout $0\le a\le2$. Equations (4) and (6) give the claimed $1603/(3200\pi)$.

Run `python3 -I verify.py` with assertions enabled. This checks the finite certificate in rational arithmetic. The compactness input and the distributional and operator reductions require mathematical review. No numerical integral enters the proof.

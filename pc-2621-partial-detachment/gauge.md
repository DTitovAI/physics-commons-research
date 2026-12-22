# Further constructions for PC-2621

## A varying centre even on one arc

Write $H$ for (7) without the optional vertical gauge. All of its eigenvalues satisfy $|z|<9$ by the Jacobi representation, $|f|\le1+3/16$ and $h\le3$. Let
$$
 g(z)=\frac{20-z}{40-z},\quad D(z)_{j,y}=g(z)^{j-1},\qquad
 R(z)=D(z)H D(z)^{-1}.
$$
A hop from $j'$ to $j$ is multiplied by $g(z)^{j-j'}$. This uses only its bounded displacement. The partial fractions have the exact form
$$
 R(z)=H+\sum_{p\in\{20,40\}}\sum_{\ell=1}^{14}\frac{A_{p\ell}}{(z-p)^\ell}.
$$
For positive displacement $e$, expand $(1+20/(z-40))^e$. For negative $e$, expand $(1-20/(z-20))^{-e}$. This is an explicit recipe for the coefficient matrices from the hopping data.

Add 14 full copies of the lattice per pole. On them put $J_p=pI+$ the lower Jordan shift on copies. Let $C_p$ inject the physical component into the first copy and let $B_p$ take the row of blocks $(A_{p1},\ldots,A_{p,14})$. Use the fixed matrix
$$
 \mathcal H=\begin{pmatrix}H&B_{20}&B_{40}\\ C_{20}&J_{20}&0\\ C_{40}&0&J_{40}\end{pmatrix}.
$$
This has finite range and fixed internal dimension. The polynomial determinant identity obtained by eliminating the copies is
$$
 \det(z-\mathcal H)=(z-20)^{14NM}(z-40)^{14NM}\det(z-H).
$$
It holds at the poles too. Thus the added levels are two flat extensive sectors away from the band, with the displayed algebraic multiplicities. In the working window right columns are $D(z)v$ for the physical component and $(z-J_p)^{-1}C_pD(z)v$ for the added blocks. Left rows are $wD(z)^{-1}$ and $wD(z)^{-1}B_p(z-J_p)^{-1}$. Here $v,w$ are the old right column and left row. These formulas give all profiles of interest, including the new horizontal skin envelope. The counts and **global** distances (11) are unchanged. Equation (11) uses only the working window. At matched inherited label the scalar detachment rule is unchanged too. A matching of *dressed* phases at two different energies would be a different comparison.

The physical dominant phases for a surface energy $E$ are now $2\pi a/3+\arg g(E)\pm\theta$. Consider $s>1$ and the arc with $a=2$ close to $u=1$. As in [the undressed construction](bands.md), its extreme imaginary part singles it out, and the imaginary part is strictly increasing there. Each interior energy near the endpoint has only this label and two dominant factors. Their centre varies: writing $E=A+iB$, both $A',B'$ are strictly positive there and $0<A,B<9$. Therefore
$$
 \frac{d}{du}\arg g(E(u))=\Im\frac{-20 E'(u)}{(20-E(u))(40-E(u))}<0.
$$
Indeed the reciprocal denominator has positive real and imaginary parts. A reflection preserving the same pair would have to swap its phases (they are neither equal nor antipodal) and its axis would be their centre modulo $\pi$. No constant axis works on this interval.

## Other orders in the hierarchy

For $1\le n<d$ take $n$ open star factors and $c=d-n$ transverse paths. Use the sum of $n$ copies of $F$ scaled by $1/n$, and the sum of $c$ transverse Jacobi matrices with a common end parameter $h=s+\epsilon\bar u$, $\bar u=n^{-1}\sum_i u_i$, implemented by the corresponding polynomial in the commuting horizontal shifts $X_i$. Here $1<s\le2$, $0<\epsilon\le1$. The diagonalization and the profiles are tensor products at fixed labels. There are $\prod_{i=1}^n N_i$ all-detached levels, counted with multiplicity for all sufficiently large transverse lengths. Each missing detachment inserts a dense $[-2,2]$ summand in place of $h+h^{-1}$. At common label a one-step gap is $g_0(h)=(h-1)^2/h$ and the gap from the all-oscillatory family is $c g_0(h)$. To ensure global separation, one may rescale the horizontal $F$ terms by an additional $\eta>0$ so small that
$$
 3\eta/16+(c-1)(g_0(s+\epsilon)-g_0(s))<g_0(s).
$$
Choose $\epsilon$ small first. The real part of the all-detached set is at least $2c+cg_0(s)-3\eta/16$, while the others have real part at most $2c+(c-1)g_0(s+\epsilon)$. This proves the order in an isolated window at fixed $s$. At $s=1$ the horizontal origin gives contact in the limit. The centres on the nonreal arms can be tested with the other labels fixed. For $n=0$, use only $d$ transverse paths with constant $h=s>1$ to obtain one corner level. No claim of a general separation among overlapping combinations is needed.

## A coupled example using the contour test

Here is a separate check on [the polynomial method](proof.md). Set $P=I_N\otimes P_1$, $Q=I-P$ and
$$
 H_0=5P,\qquad
 V= (S_N^*+S_N^2)\otimes I/8 + I\otimes S_M/8+
 (I+S_N)\otimes S_M^*/16,\qquad H=H_0+V.
$$
In all tangent and finite models $\|V\|\le1/2$. On $|z-5|=1$ the unperturbed lower bound is one. The entire straight homotopy has lower bound $1/2$. At zero coupling exactly $N$ levels are enclosed, giving $P(L)=N$ throughout. All tangents without the bottom face avoid the disk. In fact distance to the bottom alone gives the exponential estimate by grouping all nearby walls other than the bottom as in Section 2. Mixed shifts couple the two coordinates. The estimate and count persist even if matrix hoppings of small total norm mix all orbitals. This example illustrates counting and localization only. It is not used to infer individual spectral loci from moments.

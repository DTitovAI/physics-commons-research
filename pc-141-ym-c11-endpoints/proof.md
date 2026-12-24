# A lower bound of 91/200 for the SU(3) Wilson plaquette

**Partial result for [YM-C11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-C11/).** Use product Haar probability on the positive links of a four-dimensional periodic hypercube of integer side $L\ge3$. A reversed link carries the inverse matrix. Let $V_p$ denote the holonomy around one elementary square and write $X(V)=\operatorname{Re}\operatorname{Tr}V$ and $x+iy=\operatorname{Tr}V/3$ in the defining representation. Put $S=\sum_p X(V_p)$, counting each unoriented square once. The density is $\exp(2S)/Z$, so $b=2$ or $\beta_W=6$. Then
```math
                    u=E x_p>91/200=0.4550 .
```
Translation and signed coordinate symmetry make this independent of $p$. Every periodic subsequential limit has expectation at least $91/200$ by bounded continuity of this local function. No uniqueness of the limit is needed. The requested two-sided interval of width $0.001$ remains open. All terminating decimals used for the certificate are exact rationals.

## Provenance

The starting points are [my preceding bound](https://github.com/DTitovAI/physics-commons-research/blob/f859abe43d6ece0d8308c9e23e08af5c367db674/pc-141-ym-c11-sector/proof.md) and Jinchen He's [earlier divergence estimate](https://github.com/Greyyy-HJC/PC-141-C11/blob/30da5661eb364f128daa705ea047ca97d9987532/short-periods/v2/baseline/lower.md), [transfer columns](https://github.com/Greyyy-HJC/PC-141-C11/blob/30da5661eb364f128daa705ea047ca97d9987532/short-periods/v2/lower_next.md) and [short-period proof](https://github.com/Greyyy-HJC/PC-141-C11/blob/30da5661eb364f128daa705ea047ca97d9987532/short-periods/lower.md). The latter gives $u>0.4541$ already for $L\ge3$. I retain the transfer cut, the comparison of adjacent slices and the shared-link constraint. The changes are a simultaneous endpoint constraint, a decomposition by all four corner types with a joint Schur bound on the active inputs, and a quadratic trial function in the slice comparison. All estimates used below are supplied explicitly. None of the previous numerical bounds is an assumption.

## 1. Cutting the trace

Choose a time axis. On the space of square-integrable functions of all spatial links in a slice, let $K$ be product convolution with the one-link kernel $k(UV^{-1})$ for $k=e^{6x}$. Write $W$ for multiplication by the spatial weight and $P_g$ for gauge averaging over the sites. Both $K$ and $W$ commute with $P_g$ by centrality and invariance, respectively. Put
```math
 T=W^{1/2}P_g K W^{1/2}, \qquad H=W^{1/2}T^{L-1}W^{1/2}.
```
In the trace of $T^L$ the gauge averages supply the time links, and the pairs of spatial half weights reconstruct the spatial action. Hence $P_g H=H P_g=H$ and $Z=\operatorname{Tr}HK$.

For an irreducible label $R=(p,q)$ write $a_R=[k]_R$ for its character coefficient and $d_R=(p+1)(q+1)(p+q+2)/2$ for its dimension. Multiplication by the fundamental character $\chi_3$ adds $(1,0),(-1,1),(0,-1)$ and multiplication by $\chi_{\bar 3}$ adds the opposite steps, omitting negative coordinates. Thus the exponential series with $6x=\chi_3+\chi_{\bar3}$ has positive coefficients, summable with dimension weights by evaluation at the identity. The convolution eigenvalues are $a_R/d_R$ by Schur orthogonality. This gives positive trace-class $K,T$ and positive $H$ for either parity of $L$. We use normalized eigenvalues $\lambda_R=a_R/(a_0 d_R)$, writing $0$ for the trivial label in subscripts.

Let $\rho=K^{1/2}HK^{1/2}/Z$ and let $\pi_R$ be the one-link label probabilities in this density matrix. Inserting a central function $F$ in a temporal kernel and using the symmetry of the hypercube gives
```math
 E F(V_p)=\sum_R(\pi_R/a_R)[Fk]_R,\qquad 0\le \pi_R/a_R\le d_R .
```
Indeed the new one-link eigenvalues are $[Fk]_R/d_R$. Insertions $1/k$ and $\chi_R/k$ give $\pi_0/a_0$ and $\pi_R/a_R$, up to a uniform choice of dual orientation. Now use $|\chi_R|\le d_R$ and $a_0\ge1$. We need only functions for which the products have absolutely summable dimension-weighted coefficients.

For a spatial square let $O$ multiply by its $x$. A prime denotes translation by one time step. Define
```math
 J_0=H^{1/2}K^{1/2}/\sqrt Z,\qquad
 J_1=H^{1/2}O K^{1/2}/\sqrt Z .
```
Insertion at one or both ends of the kinetic step yields the Hilbert–Schmidt identities
```math
 J_0^*J_0=\rho,\qquad \operatorname{Re}\langle J_0,J_1\rangle=u,\qquad
 \|J_1\|^2=C=E[xx'] .
```

## 2. Two constraints at a common link

Orient the four links cyclically. Call labels $3,\bar3$ arrows, and all nontrivial labels other than these higher labels. Let $N,h$ count nontrivial and higher labels on the square. Set $s=E_\rho N/4$, $h_*=E_\rho h/4$, where $E_\rho$ is trace against $\rho$. A corner is eligible if its two arrows agree in this cyclic orientation. Let $P$ count eligible corners, and let $F$ sum their projections onto the singlet. At fixed Peter–Weyl labels, endpoint indices at distinct vertices are separate tensor factors. The four corner projections therefore commute. The state need not be a product.

Write $j$ for the number of adjacent pairs of eligible corners and $Q$ for the corresponding sum of products of singlet projections. Then
```math
 E_\rho(9Q-j)\le 8(s-h_*),\qquad E_\rho(3F-P)\le2(s-h_*). \tag{1}
```
Fix all spatial labels. At one end of a common link, the eligible projections pair its three-dimensional index with different neighboring indices. Two of the corresponding isometries have overlap of norm $1/3$ by contracting the normalized singlets $\sum_i e_i\otimes e_i^*/\sqrt3$. For both ends together the overlap is $1/9$ because the neighboring indices are distinct at both ends. This holds even for $L=3$ since two different incident squares share no other link.

For $m>0$ isometries with pairwise overlap at most $1/d$ the sum of their range projections is bounded by $1+(m-1)/d$ via the block Gram matrix. For $m=0$ the sum is zero. Hence $d$ times the sum minus the number of eligible partners is at most $d-1$ times the indicator that the common link carries an arrow. For both ends sum the $d=9$ bound over links. For one end sum the $d=3$ bound over all link ends. Each corner is counted twice in the latter sum. The spatial slice has equally many links and squares, which proves (1) after averaging.

Choose
```math
 (a,t,r,w,c,b_0)=(0.343,0.1784,0.5222,0.08336,0.915,0.046),
 \qquad D=a+tN+rh+w(9Q-j)+b_0(3F-P).
```
The symbol $b_0$ here is called b in the arithmetic script and is unrelated to the coupling. Sections 3 and 4 establish
```math
 2\operatorname{Re}\langle J_0,J_1\rangle\le E_\rho D+\|J_1\|^2/c. \tag{2}
```
Using (1) we then get
```math
 2u\le a+\alpha s+(\zeta-\alpha)h_*+C/c,\qquad
 \alpha=4t+8w+2b_0=1.47248,\quad \zeta=4(t+r)=2.8024. \tag{3}
```

## 3. Transitions at fixed corner types

Decompose by the four link labels $z$ and by the four irreducible types $\tau$ at the vertices under the gauge action restricted to the links of this square. The other links are spectators. The gauge-invariant $O$ preserves $\tau$, and $D$ acts by a scalar $D_z$ for fixed $\tau$. Use entire isotypic spaces, including all output multiplicities.

If any link carries a higher label then $D_z>c$. For a lower bound put $Q=F=0$ and enumerate the four choices trivial, either arrow or higher at each link. The minimum with a higher label is $1.0436$. Thus all inputs with $D_z<c$ use only trivial labels and arrows. At a corner with adjacent labels $i,j$ the input type occurs in $i^*\otimes j$ up to simultaneous dualization. These small input products are multiplicity-free.

Let $P_z$ be the joint projector at the given $\tau$. With $K_\square$ denoting the four normalized convolutions,
```math
 J_1P_z=J_0 K_\square^{-1/2} O K_\square^{1/2}P_z .
```
Only finitely many local labels occur in the image for any such input. This equality never requires a global unbounded inverse. The other convolution factors commute with $O$.

Each term in $O$ is a loop of type $B=3$ or $\bar3$, divided by six. On a link the output $y_e$ occurs in $z_e\otimes B$. For fixed input the two terms have disjoint outputs by the center action. For two adjacent inputs $i,j$ and outputs $T,U$, choose isometric embeddings of these outputs. At the corner one contracts the auxiliary index, sending a Hilbert–Schmidt unit matrix $X$ to
```math
                 \iota_T^*(X\otimes I_B)\iota_U .
```
This follows by expanding the four auxiliary indices around the trace. Transposing the endpoint convention preserves all norms. In the normalized matrix-coefficient basis each link adds a squared factor $d_i/d_T$. The remaining contractions act on separate vertex factors. On each input corner type the squared norm is scalar by equivariance and multiplicity one. Write $R_v$ for this value before the link dimension factors.

- For both inputs trivial $R_v=3$. For exactly one trivial it is the dimension of the output on the arrow side divided by three. This follows by partial trace of the output projection over the auxiliary index.
- For equal arrows the scalar type gives $\mathbf1_{T=U}d_T/3$ by inserting $I/\sqrt3$. The sum over all nine input matrix units is $d_Td_U/3$ by partial trace. Subtract and divide by eight to obtain $(d_Td_U-\mathbf1_{T=U}d_T)/24$ on the adjoint type.
- For opposite arrows one output is symmetric or antisymmetric of dimension $d=6$ or $3$, and the other is trivial or adjoint. For trivial the result is $\mathbf1_{d=\dim\tau_v}/3$ since singlet contraction vectorizes $X/\sqrt3$ with the indicated symmetry. Summing over both choices on the second side gives $d/3$ by partial trace, so for adjoint the result is $(d-\mathbf1_{d=\dim\tau_v})/3$.

The [color-space calculation](audit.py) checks these identities by explicit symmetric, antisymmetric, trace and traceless projections including the mixed inner products. Thus the squared block norm for input $z$ and reachable output $y$ is
```math
 \frac1{36}\prod_v R_v\prod_e
 \frac{d_{z_e}\lambda_{z_e}}{d_{y_e}\lambda_{y_e}} .
```
Use eigenvalue 1 for the trivial representation, $0.42253\le\lambda_3=\lambda_{\bar3}\le0.42254$, $\lambda_6=\lambda_{\bar6}\ge0.1359$ and $\lambda_8\ge0.1622$, verified in §6. Round each resulting upper square root upwards to a multiple of $10^{-8}$ by exact squaring. Call the nonnegative matrix of bounds $M_{zy}$, inputs indexing rows. As a normalization test, when there is a trivial input link the squared norms for each sign sum to one before the convolution factors and the factor $1/36$, by character orthogonality on that link.

## 4. Joint control of active inputs

Fix $\tau$ and let $A$ be the inputs with $D_z<c$. Let $E$ in this section denote the reachable output labels outside $A$. We check $D_y>c$ for every $y\in E$. Put
```math
 X_z=\|J_0P_z\|_{\rm HS},\qquad R_z=\|(cJ_0-J_1)P_z\|_{\rm HS}/\sqrt c .
```
Using the triangle inequality and $\|AB\|_{\rm HS}\le\|A\|_{\rm HS}\|B\|_{\rm op}$ on each output in §3 gives the componentwise inequality
```math
 B X_A\le\sqrt c\, R_A+M_{AE}X_E,\qquad B=cI-M_{AA}.
```
The row sums of $B$ are positive, hence the inverse is entrywise nonnegative by the geometric series. With $\Delta_A=\operatorname{diag}(c-D_z)$ and $\Delta_E=\operatorname{diag}(D_y-c)$ the certificate verifies
```math
 B\Delta_A^{-1}B^{\mathsf T}-cI-M_{AE}\Delta_E^{-1}M_{AE}^{\mathsf T}\succ0 .\tag{4}
```
Multiplying on the left by $\Delta_A^{1/2}B^{-1}$ and on the right by its transpose shows that
$\Delta_A^{1/2}B^{-1}[\sqrt c I,\ M_{AE}\Delta_E^{-1/2}]$
has norm at most one. Applying this to the concatenation of $R_A$ and $\Delta_E^{1/2}X_E$ proves
```math
 \sum_{z\in A}(c-D_z)X_z^2\le
 \sum_{z\in A}R_z^2+\sum_{y\in E}(D_y-c)X_y^2 .
```
A shared output is counted only once on the right. Its contributions from different inputs already occur together in the product in (4). All labels outside $A\cup E$ have nonnegative surplus $D_z-c$. Sum over $\tau$ using orthogonality of the right projectors, without commuting them through $\rho$. This gives $c\|J_0\|^2-E_\rho D\le\|cJ_0-J_1\|^2/c$, which expands to (2).

The [rational certificate](certificate.py) enumerates the $3^4$ small input strings and all compatible corner types. Exact symmetric elimination in (4) gives 113 matrices of order one, 29 of order two and four of order three. Every pivot exceeds $7/100000$, and every row sum of $B$ exceeds $0.816$.

## 5. Conditional norms and the adjacent slice

Use $\langle A,B\rangle=-\operatorname{Tr}(AB)$ on $\mathfrak{su}(3)$ with an orthonormal basis $H_i$. Invariance and the trace give $\sum H_i^2=-8I/3$. With any subset of links pinned, consider a square with holonomy $V$ and $j\ge1$ free sides. For a unit $H$, left multiply each free side in cyclic orientation by $A_e^{-1}\exp(tH/j) A_e$, with $A_e$ the original prefix before that side. This triangular transformation preserves product Haar measure and sends $V$ to $e^{tH}V$. Prefixes change by left factors generated by $H$ itself, so the transported generators stay constant along their own flow. Denote its derivative by $D_H$.

In this paragraph use conditional expectation and put $m=\|EV\|_{\rm op}$. Integration by parts with $\ell_H=2D_H S$ gives $E\ell_H=0$ and
```math
 E\ell_H^2=-2E D_H^2 S\le2(m+5/j).
```
The central contribution before the factor two is bounded by $m$ since $-H^2$ has trace norm one. Each of $5j$ other squares uses just one changed side with cost at most $1/j^2$. The covariance of the eight $\ell_{H_i}$ is therefore bounded by $2(m+5/j)I$. Choose a unit vector $v$ attaining $\|EVv\|=m$. Integration by parts gives $E[(Vv-EVv)\ell_{H_i}]=-H_iEVv$. For each real coordinate of the centered vector the squared norm of its correlations with these eight scores is bounded by $2(m+5/j)$ times its variance. Summing real and imaginary coordinates yields
```math
 \tfrac83 m^2\le2(m+5/j)(1-m^2).
```
It follows that $m<0.81$ for $j=3$ and $m<0.91$ for $j=1$. Substitute the proposed bounds after dividing by $1-m^2$ and check strict increase of the difference above each proposed bound. The case $m=1$ is excluded directly. A single time connector with all other links fixed has the latter bound since the surrounding factors are unitary.

Return to the unconditioned measure. Write $D_i$ for the flow on all four sides of the chosen spatial square, with generator $H_i$. On functions of its holonomy this is left differentiation by $H_i$. Write $\Delta=\sum D_i^2$ and $\Gamma(f,h)=\sum_i D_i f D_i h$. Put
```math
 g=0.236x-0.061x^2+0.0117y^2,\qquad G_g=\Gamma(g,g),\qquad
 B_g=\Delta g+2\sum_i D_i g D_i S.
```
For every smooth lattice function $\phi$ we have $E[B_g\phi]=-E\sum_i D_i g D_i\phi$. Consequently
```math
 E B_g^2=E[-\Gamma(g,\Delta g)+\Delta G_g/2]
       -2 E\sum_{ij}(D_i g)(D_j g)D_iD_j S .
```
Indeed $\sum_i (D_i g)D_iD_jg=D_j G_g/2$ by antisymmetry of the structure constants in the orthonormal basis. Only functions of the square itself are used in this commutation. Another integration by parts converts $-E\sum_j D_j G_g D_j S$ to $E\Delta G_g/2$.

The central face $X=3x$ contributes $-6\Gamma(g,\Gamma(g,x))+3\Gamma(x,G_g)$ inside the expectation by the product rule. For any of its twenty neighbors, condition on the four central links. This fixes $H_g=\sum_i D_i g H_i$ and its transports, and leaves three free sides of the neighbor. In the contracted second derivative we can hold the coefficients $D_i g$ fixed at the evaluation point and use the flow with generator $H_g$. The changed side inserts a conjugate of $H_g^2/16$ with trace norm $G_g/16$. The conditional bound therefore gives total neighbor cost at most $2\cdot20\cdot0.81\,E G_g/16$.

For $E[B_g B_g']$ integrate by parts on the first square. The derivative of the second expression sees only the four time faces joining one side of each square. Each mixed trace has two generators with Hilbert–Schmidt norms $\sqrt{G_g}/4$ and $\sqrt{G_g'}/4$, and two time connectors. Condition on all links except one connector, which occurs exactly once. Its conditional mean has norm at most $0.91$. The trace inequality and $E\sqrt{G_gG_g'}\le E G_g$ give
$|E[B_g B_g']|\le(0.91/2)E G_g$.
All incidences used here hold from $L=3$ onwards. Opposite one-step shifts reach different slices, and distinct squares at a link share no other link.

Expand $E[(x-x'+B_g-B_g')^2]/2\ge0$ using $E[B_g x']=E[B_g' x]=0$. Since $2\cdot20\cdot0.81/16+0.91/2=2.48$, we have $C\le E\mathcal P$ with
```math
 \begin{aligned}
 \mathcal P={}&x^2-2\Gamma(g,x)-\Gamma(g,\Delta g)+\tfrac12\Delta G_g\\
 &-6\Gamma(g,\Gamma(g,x))+3\Gamma(x,G_g)+2.48G_g .
 \end{aligned}\tag{5}
```
The polynomial computation uses
```math
 \Gamma(x,x)=1/6+x/3-x^2/2+y^2/6,\quad
 \Gamma(y,y)=1/6-x/3+x^2/6-y^2/2,\quad
 \Gamma(x,y)=-(1+2x)y/3 .
```
These follow from $\sum_i\operatorname{Tr}(H_i A)\operatorname{Tr}(H_i B)=-\operatorname{Tr}(AB)+\operatorname{Tr}A\operatorname{Tr}B/3$ and $\operatorname{Tr}(V^2)=(\operatorname{Tr}V)^2-2\overline{\operatorname{Tr}V}$. Use the product rule and $\Delta(x,y)=-8(x,y)/3$ for the Laplacian.

## 6. Finite character certificate

Put $U=0.455$, $\sigma=8.422$, $\epsilon=0.00002$ and let $z_R$ be $0,\alpha,\zeta$ for trivial, arrow and higher labels respectively. Write
```math
 F_R=\mathcal P-c(2+\sigma)x+c(a+\sigma U+z_R)+\epsilon .
```
Equations (3), (5) and the class-function insertion of §1 give
```math
 \begin{aligned}
 0&\le c(a+\alpha s+(\zeta-\alpha)h_*-2u)+E\mathcal P\\
  &=c\sigma(u-U)-\epsilon+\sum_R\frac{\pi_R}{a_R}[F_R k]_R .
 \end{aligned}
```
Here $E_\rho z_R=\alpha s+(\zeta-\alpha)h_*$ and only the constant part of $F_R$ depends on the label at which the coefficient is read.

For $k_n=\sum_{j=0}^n(6x)^j/j!$, $n>4$, the dimension-weighted absolute sum of omitted character coefficients is bounded by
```math
 T_n=\frac{6^{n+1}}{(n+1)!}\frac{n+2}{n-4}.
```
This is a geometric bound with ratio $6/(n+2)$. The norm is submultiplicative by the tensor rules, and $x,y$ have norm one. Put $P_*=\mathcal P-c(2+\sigma)x$. In the sum weighted by $\pi_R/a_R\le d_R$, the tail is bounded by $T_n$ times the sum of absolute monomial coefficients of $P_*$ plus $T_n$ times the largest absolute constant $c(a+\sigma U+z_R)+\epsilon$.

At $n=32$ the [script](certificate.py) uses the sum of the two tensor shifts divided by six for $x$ and their difference divided by $6i$ for $y$. Only even powers of $y$ occur. It checks all coefficients $[F_R k_{32}]_R\le0$, including the boundary of the finite support. The omitted contribution is smaller than $1.21\cdot10^{-10}<\epsilon$. For the eigenvalue bounds in §3 the coefficients of $k_{32}$ are used with the one-sided addition of $T_{32}$ to the numerator or denominator as appropriate. All sign tests, square-root enclosures and remainders use rational arithmetic.

Thus $c\sigma(u-U)>0$. This proves the stated lower endpoint.

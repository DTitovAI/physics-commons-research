# The constant in the hard-cutoff transition for the Wilson SU(2) Gram vacuum

**Partial result for [YM-R11](https://openrsi.foundation/openrsi-physics/yang-mills/YM-R11/).** This concerns the discrete transfer at fixed spacing, $b=10$ and $\beta_W=20$. The estimate is for the loss of the leading eigenvalue, the retained norm of the exact Gram vacuum, and the accuracy of a finite comparison. It does not separate the top two retained eigenvalues uniformly.

## 1. Statement

Use normalized Haar measure on the independent positive links of the four-dimensional periodic lattice. All periods are integers at least four. On each unoriented square use the weight $k(g)=\exp(10\chi_1(g))$, with $\chi_j$ the SU(2) character of spin $j/2$ and $d_j=j+1$. In each time slice there are $E=3L^3$ spatial links and $E$ spatial faces for a cubic spatial torus of side $L$. The proofs also work on rectangular spatial tori with $E$ three times the number of spatial sites.

Let $K$ be product convolution by $k$ over spatial links and $W$ multiplication by the product of spatial weights. Work on the invariant subspace for site gauge transformations. The symmetric transfer $T=W^{1/2} K W^{1/2}$ and the Gram operator $B=K^{1/2} W K^{1/2}$ have the same nonzero eigenvalues $\lambda_i$, ordered from $i=0$ downwards with multiplicities. Let $\Omega$ be the unit top eigenvector of **$B$**, and $P$ the joint projection onto labels at most $n$ on every spatial link. Write $\mu_i$ for the eigenvalues of $PBP$ and $F_n=\|P\Omega\|^2$. The spatial weight in this compression is exact.

Put $m=n+1$ and
```math
 c=10\,\mathrm e\,4^{5/6},\qquad
 h_m=-6m\log(m/c).
```
Every estimate below is uniform in the periods. The main asymptotic statement is
```math
 \boxed{\displaystyle
 \log\left(\frac{1}{E}\log\frac{\lambda_0}{\mu_0}\right)
 =h_m+O(m^{5/6}).} \tag{1}
```
For the partition function at temporal period $M\ge4$, the same statement holds with $\lambda_0/\mu_0$ replaced by $\operatorname{Tr}B^M/\operatorname{Tr}(PBP)^M$ and $E$ by $EM$. If all six orientations are cut at the same $n$, the corresponding normalizations are $2E$ and $2EM$ respectively. Section 5 controls the other eigenvalues and the case of simultaneous spatial and temporal truncation.

For $A=\log E$, $B_*=\log A$, $C_*=\log B_*$, choose the rounded cutoff
```math
 n=\left\lfloor\frac{A}{6(B_*-C_*+d)}\right\rfloor,\qquad
 d_*=-\log(6c)=-1-\log60-\tfrac56\log4 .
```
As $E\to\infty$ with fixed real $d$,
```math
 \boxed{\displaystyle
 (\mu_0/\lambda_0,F_n)\longrightarrow
 \begin{cases}
 (1,1)&d\le d_*,\\
 (0,0)&d>d_*.
 \end{cases}} \tag{2}
```
The equality case is for this exact parameterization. It does not assert a universal limiting profile for a finer moving window. The retained norm in (2) refers to the original vacuum and the same projection in both comparisons.

[Jinchen He, §4 of the manuscript accompanying #5945](https://github.com/Greyyy-HJC/PC-141-R11/blob/82c5114c145f156ba72a2053c09a066224be8a27/proof.md) obtained the leading coefficient 6 with an $O(m)$ uncertainty in (1) and the first two logarithmic scales in (2). The last part of that section explicitly leaves the constant in the denominator unresolved. I use its uniform deformation and perpendicular-transfer argument. Two changes matter here. A space-time estimate counts how many faces can carry the least expensive labels, and a matching test uses **all four** spatial plaquettes incident to a link and projects their tensor product to its highest spin. The [source list](README.md) specifies the overlap.

## 2. Positive interpolation and a one-face estimate

The character coefficients and convolution eigenvalues are
```math
 k=\sum_{j\ge0}c_j\chi_j,\qquad
 c_j=d_j\kappa_j,\qquad
 \kappa_j=\sum_{r\ge0}\frac{10^{j+2r}}{r!(j+r+1)!},\qquad z=c_0.
```
Indeed multiplication by $\chi_1$ moves the label by one and excludes label $-1$. The multiplicity at $j$ after $j+2r$ factors is $\binom{j+2r}r-\binom{j+2r}{r-1}$ by reflection. Schur orthogonality gives the convolution eigenvalue. In particular
```math
 \frac{10^j}{j!}\le c_j\le e^{100}\frac{10^j}{j!},\qquad
 \sum_j d_j c_j=e^{20}.
```
Write $g_m=\sum_{j\ge m} c_j\chi_j$ and $k_s=k-(1-s)g_m$ for $0\le s\le1$. Here $k_0$ denotes the cutoff weight, distinct from its constant coefficient $z$. We take $m\ge81$. The dimension-weighted tail is at most $\sum_{r\ge m}20^r/r!<e^{-20}/2$, by expanding in powers of $\chi_1$ and bounding the geometric remainder (the ratio after the first term is at most $20/82$). Thus
```math
 l:=e^{-20}/2\le k_s\le e^{20}
```
and the character coefficients are nonnegative. We allow the parameter to be different for different orientations, constant for each orientation. In particular we can vary every temporal face together while keeping all spatial weights fixed.

The transfer identity follows by integrating the time links as site gauge averages and splitting each spatial weight between the adjoining steps. The convolution has nonnegative spectrum with finite trace by the dimension-weighted sum. Multiplication by the bounded spatial half weights preserves positive trace class. All factors commute with gauge averaging. The Gram and symmetric forms are the two products obtained by exchanging a factor with its adjoint. A strictly positive kernel gives a simple positive top eigenfunction of the symmetric transfer, also gauge invariant by uniqueness. For instance replacing a maximizing vector by its modulus can only increase the quadratic form, with equality only at constant phase. A nonnegative maximizer is strictly positive, so no independent orthogonal maximizer exists. All of these facts hold also at $s=0$. For temporal cutoff alone $K_0^{1/2}=P K^{1/2}$, giving $PBP$ exactly.

For a marked square $p$ let $J_p$ be the integral with its weight **replaced** by $g_m$, divided by the unmodified partition function at the present parameters. Let $a_1,\ldots,a_4$ be integers as equal as possible with sum $m$. Define
```math
 A_m=e^{-420}\frac{d_m}{\prod_i d_{a_i}}\,
       \kappa_m \prod_{i=1}^4\big(\kappa_{a_i}^3 c_{a_i}^2\big),
 \qquad D(x)=e^{100}(1+10x)e^{10x}.
```
With $t=m/40$ put
```math
 U_m=l^{-121}(4t^6)^{-m}D(4t)D(t)^{20}D(t^{5/6})^{100}.
```
I will prove
```math
                    A_m\le J_p\le U_m . \tag{3}
```
For the lower bound in (3) it suffices here that all kinetic faces in a chosen transfer direction through $p$ use the same parameter. More generally the proof lets each of the three such orientations have its own parameter. The upper bound also works in an open cylinder with fixed spatial links at the ends, provided the integration links specified below lie in the interior.

## 3. Upper bound by two layers around a square

Expand the central weight $g_m$, its twenty first neighbors (the other five faces incident to each of its four edges), and a second set defined next. In each first neighbor mark the edge opposite the shared edge. There are twenty distinct marked edges. A second face is any other square touching at least one marked edge. There are at most 100 such faces, since one of the six incidences is already a first neighbor. Only these at most 121 weights are expanded.

Here is the incidence count. In coordinates put $p$ in the 1,2 plane with corners 0 and $(1,1)$ in that plane. Sixteen of the opposite edges are boundaries of the four translates $p\pm e_3,p\pm e_4$, four edges per translate. Call these edges transverse. The other four are coplanar. The direction-1 coplanar edges are at coordinates $x_2=-1,2$ and the direction-2 ones at $x_1=-1,2$, with the running coordinate spanning $[0,1]$. In particular each opposite edge belongs to only one first neighbor. If a second face contains a transverse edge and another marked edge, it must be one of the four translates. Indeed two perpendicular marked edges there can meet only on the same translate. For parallel edges the translation between them must be a single unit in a perpendicular direction, also forcing the same translate. A square using only coplanar marked edges uses at most two because no perpendicular ones meet. Two can occur at period four. This argument applies across the seam as all distances are periodic.

In a nonzero integrated term let $j\ge m$ denote the central label, $b_f$ the first labels and $u_g$ the second labels. At a central edge the sum of the five adjoining labels is at least $j$. At a marked edge of first face $f$ the sum of the second labels touching that edge is at least $b_f$. These are necessary singlet conditions at each integrated link. They follow from the SU(2) tensor-product rule, including reversed orientations. No signs of individual expanded terms are assumed.

Assign to every first face $f$ the factor $y_f=t^{1/4}$ for a transverse opposite edge, $y_f=t^{5/12}$ otherwise. On a surviving term the following multiplier is at least one.
```math
 \frac{(4t)^j}{(4t^6)^m}
 \prod_{f}\left(\frac{t^{5/4}}{y_f}\right)^{b_f}
 \prod_g\left(\prod_{f:\ {\rm opposite}(f)\subset g} y_f\right)^{u_g}.
 \tag{4}
```
Indeed the $y_f$ factors together contribute at least 1 and $\sum_f b_f\ge4j$. Each first factor base is $t$ or $t^{5/6}$. Exactly four second bases are $t$, and the others are at most $t^{5/6}$. This gives twenty bases $t$ in total outside the center.

Take absolute values, bound characters by dimensions and drop the label constraints after inserting (4). The bound $\sum_j d_jc_j x^j\le D(x)$ follows from §2. All remaining weights outside the expanded set are positive. Reinserting the original weights costs at most $l^{-121}$ by pointwise comparison. This proves the upper bound in (3), with unused factors padded by numbers greater than one. For a cylinder use unwrapped time and the periodic spatial coordinates. The same argument bounds the absolute value of the replaced kernel by $U_m$ times its unmarked kernel on the cylinder. It only integrates the four central and twenty opposite links. Spatial half weights on the end slices are left untouched.

The logarithm of the upper bound is
```math
 -m\log(4t^6)+10(4+20)t+O(t^{5/6}+\log t)
 = -6m\log m+(6+6\log10+5\log4)m+O(m^{5/6}). \tag{5}
```
The factor 4 in the central base optimizes this leading-order allocation. A single route for the large representation need not attain the linear term.

## 4. Matching lower bound by a projected four-plaquette insertion

Choose one axis of $p$ as time, so $p$ is temporal across a spatial link $e$. Write $s$ for the interpolation parameter of that face and denote the current Gram operator by $B_s$, suppressing any other parameters. At finite time period $M\ge4$ let
```math
 \rho=B_s^M/\operatorname{Tr} B_s^M,\qquad
 Q_e=\text{projection onto labels at least }m\text{ on } e .
```
The projection commutes with the two kinetic half factors. In their product across the chosen seam it replaces $k_s$ on that link by $s g_m$. Hence
```math
                   \operatorname{Tr}(\rho Q_e)=sJ_p. \tag{6}
```
We work with $s>0$ and pass to zero by continuity of the finite integrals.

### 4.1. A vector with evenly split flux

In one spatial slice let $p_i$, $1\le i\le4$, be the four squares sharing $e$. Direct each square from the initial vertex of $e$ along a side leg, then parallel to $e$, back along the far leg, and finally along $e^{-1}$. Thus $U_{p_i}=H_i U_e^{-1}$. The four paths $H_i$ use disjoint triples of links, and none uses $e$. Let $S$ be the resulting set of 13 links and $P_0^S$ the projection onto label zero on all of them.

On the tensor product of the four representations of labels $a_i$, write $P_m^{\rm top}$ for the orthogonal projector onto the unique summand of label $m=\sum_i a_i$. Call the matrices of these unitary representations $D_{a_i}$. Put
```math
 f=\operatorname{Tr}\left(P_m^{\rm top}\bigotimes_i D_{a_i}(U_{p_i})\right),
 \qquad r=\frac{d_m}{\prod_i d_{a_i}}.
```
The projector commutes with the common action, so $f$ is gauge invariant. As a function of $U_e$ the trace selects only label $m$, since the four copies of $U_e^{-1}$ act diagonally on the selected summand. Each of the three links of path $H_i$ has label $a_i$. Conditional on $U_e$ in product Haar measure the four loop matrices are independent Haar. Matrix-coefficient orthogonality for their product group gives $\int |f|^2=r$. Thus, writing $O=M_f P_0^S$ for multiplication after projection,
```math
 Q_e O=O,\qquad O^*O=r P_0^S .
```
In particular, with $x=\operatorname{Tr}(\rho P_0^S)$, $y=\operatorname{Tr}(\rho O)$,
```math
                |y|^2\le s J_p\, r x . \tag{7}
```
This is Cauchy–Schwarz in the state $\rho$, with the two operators $Q_e$ and $O$.

### 4.2. The seam and the sign

In $x$ the thirteen selected temporal weights at the seam are replaced by $z$. Consequently $x\ge(z e^{-20})^{13}$. For $y$ the kinetic half factors on $S$ act on the constant and on $f$, respectively. Since each $a_i<m$, their ratio to the preceding scalar replacement gives
```math
 \frac{y}{x}
 =\left(\frac{s\kappa_m}{z}\right)^{1/2}
   \prod_{i=1}^4\left(\frac{\kappa_{a_i}}{z}\right)^{3/2}
   \mathbb E_{\rm seam} f . \tag{8}
```
Here the expectation uses the modified positive periodic measure of $x$, and $f$ is on one of the two slices adjacent to the seam. Indeed the kernel of the sandwiched operator on $S$ is a constant times $|f\rangle\langle1|$, with the original convolution on the other links. The Haar integrations implementing the physical trace can be restored because $O$ commutes with all site transformations. Reversing the kernel convention conjugates the expectation and leaves the estimate unchanged.

We need
```math
              \mathbb E_{\rm seam} f
              \ \ge\ e^{-80} r \prod_i c_{a_i}. \tag{9}
```
In particular the right side is positive. It would be invalid to lower-bound a general spin expansion by an individual surface without a sign argument.

Use the direction of $e$ as a new periodic time. Mark the step traversed by $e$. Among the thirteen seam changes, the five parallel links give five constant kinetic factors in the marked step. The eight side legs give four identical transverse replacements on **each** end of that step, paired by translation. The four spatial squares $p_i$ now give four different kinetic factors in the very same marked step. None is one of the five constants.

At first remove the weights of those four squares and let $Z_\emptyset$ be the resulting seam integral. The seam integral without removals is at most $e^{80}Z_\emptyset$. In the numerator containing $f$, expand those four weights in characters. To check signs for each tuple of expansion labels $b_i$, call the four transverse link matrices at one end $A_i$ and their counterparts at the other $B_i$, oriented outwards from the central vertex at each end. With the rotated time links temporarily equal to the identity, the four holonomies are $A_i B_i^{-1}$. Put $F(A)=\bigotimes_i D_{a_i}(A_i)$. The marked four-link kernel is
```math
 H_b(A,B)=\operatorname{Tr}\big(P_m^{\rm top} F(A)F(B)^*\big)
                \prod_i\overline{\chi_{b_i}(A_i B_i^{-1})}.
```
Conjugating each character leaves it unchanged for SU(2). The first factor is the Hilbert–Schmidt Gram kernel of $P_m^{\rm top}F(A)$, and each other factor is a positive kernel. Products are positive by taking tensor products of the feature spaces. The kernel commutes with simultaneous gauge change on the two boundaries, since the matrices $A_i B_i^{-1}$ then transform by a common conjugation. The other kinetic factors act on disjoint variables. Restoring the rotated time links amounts to the commuting orthogonal gauge projection. Equivalently, in the four relative matrices substitute $B_i\mapsto g_0 B_i g_i^{-1}$ with the new time-link variables $g$ and integrate.

To see how this operator order enters the partition function, let $V$ denote the unmodified transverse weight for the new direction, $A_{\rm tr}$ its symmetric transfer, $C_b$ the exceptional convolution kernel (including the marked block and the five constants), and $R$ the multiplier by the **full** ratio of the transverse weights at a modified end to $V$. This ratio is the same at either end. If the new time period is $L_e$, the numerator term without its scalar coefficients is
```math
 \operatorname{Tr}\big[(R V^{1/2} C_b V^{1/2} R)\, A_{\rm tr}^{\,L_e-1}\big].
```
The other steps supply the original half weights at the ends, which explains the full ratio. The trace is a positive linear functional of $C_b$. Only the product of two positive operators is used. The same formula with the constant kernel 1 on the four links gives $Z_\emptyset$.

For $b_i=a_i$, integrating $H_a(A,B)$ over $B$ gives $r$ for every $A$. Indeed the character product is the conjugate trace of $F(A)F(B)^*$, and Schur orthogonality gives $\operatorname{Tr}P_m^{\rm top}/\prod_i d_{a_i}$. Thus the constant subspace is an eigenspace with eigenvalue $r$ on these four variables. Positivity on its orthogonal complement gives $H_a\succeq r\,|1\rangle\langle1|$. More explicitly, for any vector on the four links split off its constant component. There is no cross term because the kernel is self-adjoint and takes constants to constants. Tensoring with the other positive kinetic kernels preserves the order. Both sides commute with the simultaneous site action, so projecting onto invariant vectors preserves the order too. Congruence by the identical end multipliers now preserves the inequality inside the trace. Keeping this term alone gives a numerator at least $r Z_\emptyset\prod_i c_{a_i}$, since the coefficients of the other terms are nonnegative, and each $a_i$ is retained. This proves (9).

### 4.3. Cost of the split

Combining (7)–(9) and the bound on $x$ gives
```math
 J_p\ge x r e^{-160}\frac{\kappa_m}{z}
                 \prod_i (\kappa_{a_i}/z)^3 c_{a_i}^2
 \ge A_m.
```
There are exactly thirteen denominator factors $z$ and they cancel. This proves (3). By the character bounds and Stirling's formula,
```math
 \begin{aligned}
 \log A_m
 &= -m\log m-5\sum_i a_i\log a_i
            +6m(1+\log10)+O(\log m)\\
 &= -6m\log m+5m\log4+6m(1+\log10)+O(\log m).
 \end{aligned} \tag{10}
```
The four nearly equal labels supply the linear gain $5m\log4$ over putting all the label on one plaquette. This is the same term as in the upper bound (5).

## 5. Finite traces, the vacuum and ordered eigenvalues

In one interpolation let only the kinetic faces run from cutoff to exact. In a second version let all orientations run together. Write $a=1,2$ respectively, $Z_s$ for the current partition function, $T_s$ for the symmetric transfer, and $\lambda_i(s)$ for its ordered eigenvalues (pad by zeros). In both versions $T_1=T$. There are $a EM$ altered faces. Differentiating a finite integral and using (3) gives
```math
 a EM A_m\le \log(Z_1/Z_0)\le a EM U_m. \tag{11}
```
Here $Z_0$ is the cutoff integral. For fixed spatial size, taking $M\to\infty$ in (11) after division by $M$ gives
```math
 a E A_m\le\log\frac{\lambda_0(1)}{\lambda_0(0)}
                  \le a E U_m . \tag{12}
```
Indeed the trace of each positive transfer power has $M$th root tending to its top eigenvalue. The same integration on any subinterval proves monotonicity of the top, including for simultaneous truncation. The constant trial vector in the cutoff Gram form gives
$\lambda_0(0)\ge z^E\int W_0\ge(zl)^E>0$, where $W_0$ is its spatial weight. Equations (5) and (10) prove (1).

At exact weights and fixed spatial volume send $M$ to infinity in (6), using simplicity of the top and trace class. The commuting union bound gives $1-F_n\le E U_m$. Also $B\succeq\lambda_0|\Omega\rangle\langle\Omega|$, hence $\mu_0\ge\lambda_0 F_n$. Thus
```math
        1-E U_m\le F_n\le\mu_0/\lambda_0\le e^{-E A_m}. \tag{13}
```
These inequalities use the actual Gram vacuum.

### 5.1. A joint comparison without aligning eigenvectors

For the two interpolations above and **every** index $i$,
```math
 \big|\lambda_i(1)^5-\lambda_i(0)^5\big|
                \le 5a E U_m\,\lambda_0(1)^5 . \tag{14}
```
In particular spatial weights can be truncated as well as kinetic weights. Spatial truncation need not give an ordered perturbation on each excited eigenspace.

Write the kinetic contribution to $T_s'$ as $D_s=W_s^{1/2}K_s'W_s^{1/2}$. On the physical space the kernel of $T_s^2 D_s T_s^2$ consists of $E$ single marked insertions in the middle step of a five-step cylinder. All four central and twenty opposite links are integrated. For example if the marked step spans slices 0 and 1, even the spatial opposite links at times $-1,2$ are interior with ends $-2,3$. The expanded second faces only touch those ends through full kinetic factors. The cylinder estimate of §3 gives pointwise domination in absolute value by $E U_m$ times the unmarked five-step kernel. Taking moduli of vectors preserves gauge invariance. Consequently
```math
 \|T_s^2 D_s T_s^2\|\le E U_m\,\lambda_0(s)^5 .
```
For the spatial change let $H_s=W_s'/W_s$ as a multiplication operator (zero in the kinetic-only version). The derivative term is $(H_sT_s+T_sH_s)/2$. The corresponding middle-slice insertion in $T_s^2 H_s T_s^2$ uses a four-step cylinder with ends $-2,2$. All expanded links requiring singlet constraints are again interior. Thus
```math
 \|T_s^2 H_s T_s^2\|\le (a-1) E U_m\,\lambda_0(s)^4.
```
Here $H_s$ changes exactly one complete spatial weight per term. Gauge projection anywhere between steps gives the same physical matrix element. These kernel comparisons are with the positive unmarked measure on the cylinder with the two end configurations fixed.

On the eigenspace of a positive eigenvalue $\lambda$, every unit vector $v$ satisfies
```math
 \lambda^4|\langle v,T_s'v\rangle|
 \le E U_m\lambda_0(s)^5+(a-1) E U_m\lambda\,\lambda_0(s)^4
 \le a E U_m\lambda_0(1)^5 .
```
For completeness each ordered eigenvalue is Lipschitz at fixed volume by the min–max principle and norm differentiability with bounded derivative. At a positive eigenvalue the slopes are bounded by the extreme quadratic forms of the derivative on the whole eigenspace. To see this, the eigen-equation at $s+h$ and spectral isolation at $s$ show the component orthogonal to that eigenspace is $O(|h|)$, by the inverse on its complement. Its contribution to the Rayleigh quotient of $T_s$ relative to $\lambda$ is $O(h^2)$. This yields the claimed bound at differentiability points even in a multiple cluster. At zero the fifth power has zero derivative. Integrating proves (14).

Take $r_0=\lambda_1(0)/\lambda_0(0)$ for the finite matrix. In particular
```math
 \max(0,e^{-5a E U_m}r_0^5-5a E U_m)
 \ \le\ \big(\lambda_1/\lambda_0\big)^5
 \ \le\ \min(1,r_0^5+5a E U_m). \tag{15}
```
For the upper side use $\lambda_0(0)\le\lambda_0(1)$, and for the lower side use $\lambda_0(0)/\lambda_0(1)\ge e^{-aEU_m}$. For kinetic truncation alone the compression order also holds. In both versions (14) compares ordered eigenvalues of the entire operators, so an off-diagonal block is never discarded without an estimate. The dimension is finite at $s=0$ because each kinetic label is at most $n$. The lower bound in (12) on the loss does not by itself bound the error in the *ratio* from below.

### 5.2. Finite arithmetic

For simultaneous cutoff only finitely many $c_j$ occur. They can be enclosed to any precision by the series in §2. After retaining terms through $r=R$, bound the tail by the next term times $(1-100/((R+2)(j+R+3)))^{-1}$ whenever the denominator is positive. Characters follow the recursion $\chi_{j+1}=\chi_1\chi_j-\chi_{j-1}$. The integrals of products of these polynomials, including site gauge projection, use the normalized Haar moments on unit quaternions. A monomial odd in any coordinate integrates to zero. For powers $2r_i$ the integral is $\prod_i(1/2)_{r_i}/(2)_{\sum_i r_i}$ using rising factorials, by radial integration of an isotropic Gaussian. This gives a finite matrix by restricting the Gram form to the retained Peter–Weyl subspace, or a finite polynomial for each periodic trace. No efficient large-volume algorithm is asserted.

For example, if both spatial and temporal weights are truncated in the two-cube test of [#4310](https://github.com/OpenRSI-Foundation/physics-commons/issues/4310), write $\widehat Q_N$ for the resulting $Z_{2N}/Z_N^{16}$. Equation (11) implies
```math
 |\log Q_N-\log\widehat Q_N|\le96N^4(U_m-A_m).
```
The two signed log errors being subtracted each lie between $96N^4 A_m$ and $96N^4 U_m$. This bound is only asymptotically useful. It gives no lower bound for the unknown physical $Q_N$ without a finite computation.

## 6. Where the cutoff changes behavior

For (2) put $H=B_*-C_*+d$. Since $m=A/(6H)+O(1)$ and $\log m=B_*-\log6-\log H+O(H/A)$,
```math
  \log E+h_m
    =6m\left[d+\log(6c)+\log(H/B_*)\right]+O(H). \tag{16}
```
When $d\ne d_*$, the sign of the constant inside the brackets decides whether $E U_m\to0$ or $E A_m\to\infty$. At equality $\log(H/B_*)\sim-C_*/B_*$. Its negative contribution of order $m C_*/B_*$ dominates both $m^{5/6}$ and the rounding cost $O(H)$. Thus $E U_m\to0$ also at equality. Equations (12)–(13) give (2). The same threshold applies to the leading eigenvalue of simultaneous cutoff by (12). Replacing $E$ by $EM$ in the prescription gives the corresponding relative partition-function transition by (11). It need not be a necessary threshold for a ratio of two partition functions.

One can also localize the remaining window. For $x>c$ let $6x\log(x/c)=\log E$. In the range $m/x\to1$, if $|m-x|$ grows faster than $x^{5/6}/\log x$, the sign of $m-x$ decides between retention and loss, by the mean value theorem and (5), (10). No value at the center of that narrower window is claimed.

**Remaining physical question.** Even a small certified $5a E U_m$ in (15) must be accompanied by a uniform bound on $r_0$ with a positive margin, or by another proved input such as a sufficient measured purity. Neither is established here. A volume-dependent spectrum can have vanishing relative truncation error and a vanishing gap at the same time. No continuum mass gap follows.

# A two-mesh estimate for the upwind Godunov scheme on straight-line systems

Denis Titov, assisted by OpenAI Codex

## 1. Statement

Consider [PC-3141](https://openrsi.foundation/openrsi-physics/commons/p/PC-003141/). Work near zero with a smooth flux $f$ in $d$ components. The matrix $Df$ is strictly hyperbolic with speeds in $(0,1)$, all fields are genuinely nonlinear and their integral curves are straight. On the line let $\bar u\in L^1$ have sufficiently small $V_0=\operatorname{TV}(\bar u)$. Write $U_h^0$ for its averages on $[ih,(i+1)h)$ and $U_h^n$ for the cell function at step $n$, with update

$$
U'_i=U_i-f(U_i)+f(U_{i-1}).
\tag{1}
$$

**Theorem.** For all $h,s>0$, with $H=h+s$, and $t\ge 0$,

$$
\|U_h^{\lfloor t/h\rfloor}-U_s^{\lfloor t/s\rfloor}\|_1
 \le C V_0\big(H+\sqrt{tH}\big).
\tag{2}
$$

Consequently, for the standard Riemann semigroup $S$ and the Godunov approximation including the usual within-step Riemann reconstruction,

$$
\|u_h(t)-S_t\bar u\|_1\le C V_0(h+\sqrt{th}).
\tag{3}
$$

All constants and the smallness threshold can be fixed from the flux on a neighborhood of zero. The right side of (3) is bounded by $C'(1+t)\sqrt h\,|\log h| V_0$ for $0<h\le e^{-1}$. No condition on a numerical shock set or its cardinality enters.

The proof uses straight-line cancellation and the different-family interaction mechanism of Bressan and Jenssen [1]. We compare a **finite** difference of states on two grids, smear the comparison in space and advance just one grid per step of an auxiliary random clock. The two spatial fluxes then have the same coefficient. This comparison leaves both numerical schemes deterministic. The only external convergence theorem needed is [1, Theorem 2] to identify the limit in (3).

## 2. Coordinates and one-step defects

For two states $a,b$ use the symmetric-in-endpoints matrix

$$
A(a,b)=\int_0^1 Df((1-\xi)a+\xi b)\,d\xi .
$$

It need not be a symmetric matrix. Use its ordered eigenvalues $\sigma_k(a,b)$, a smoothly oriented basis of unit right eigenvectors $r_k(a,b)$ and the dual rows $\ell_k(a,b)$. These are smooth on a small product of balls by simplicity at $(0,0)$. Take the same orientation under interchange of endpoints. Shrink the neighborhood so all speeds lie in compact subintervals of $(0,1)$ ordered by family with a fixed positive gap $g$ between any two different intervals. For $d=1$ all different-family sums are empty and one may take $g=1/2$. Define

$$
q_k(a,b)=\ell_k(a,b)(b-a),\qquad F_k(a,b)=\sigma_k(a,b)q_k(a,b).
$$

Thus $q$ is antisymmetric, $\sum_k|q_k|\asymp |b-a|$, and the decompositions of $b-a$ and $f(b)-f(a)$ use coefficients $q_k$ and $F_k$ in the same basis. At a fixed first or second endpoint, $q$ gives smooth coordinates for the other by the inverse function theorem at the diagonal. All substitutions below are on nested small balls so the coordinate maps, their inverses and the updates are defined with uniformly bounded derivatives up to order two.

On a $k$-line the unit eigenvector is constant, say $r$. The averaged matrix on any subsegment has that same eigenvector with eigenvalue in interval $k$. For $b=a+z r$ one has $q=z e_k$, and $f(b)-f(a)=F_k(a,b)r$. Conversely a pure $k$ coordinate gives precisely this point by local uniqueness of the inverse. Signed lengths and signed flux differences therefore add along the line, also for backtracking.

**Spatial waves.** Write $w_{ik}=|q_k(U_{i-1},U_i)|$, $b_{ik}=\sigma_k(U_{i-1},U_i)$ and

$$
D_i=\sum_{k<l}(w_{ik}+w_{i-1,k})(w_{il}+w_{i-1,l}),\qquad
D=\sum_i D_i,\qquad V=\sum_{i,k} w_{ik}.
$$

Then
$$
w'_{ik}\le (1-b_{ik})w_{ik}+b_{i-1,k}w_{i-1,k}+C D_i.
\tag{4}
$$

Indeed hold $U_{i-1}$ fixed, use the two signed jump vectors as variables and subtract the signed transport on the right from $q_k(U'_{i-1},U'_i)$. This smooth defect is zero when the two jumps use only one common family, by (1) and the line identities. Group the variables into pairs indexed by family. A smooth function vanishing on each single group is bounded by $C$ times the sum of pairwise products of group norms. To see this, add groups in order and subtract from each increment the increment with all earlier groups zero. Integrating the mixed second derivatives gives the asserted bound. Taking absolute values proves (4). This is the cancellation behind [1, Lemma 1] in averaged-matrix coordinates.

**Waves between grids.** Let $U,Z$ be the current arrays, at arbitrary step numbers. Put $p_{ij,l}=|q_l(U_i,Z_j)|$, $a_{ij,l}=\sigma_l(U_i,Z_j)$. In a step of $U$ alone,

$$
p'_{ij,l}\le (1-a_{ij,l})p_{ij,l}+a_{i-1,j,l}p_{i-1,j,l}
  +C\left(D_i^U+\sum_{k\ne r}w^U_{ik}p_{ij,r}\right).
\tag{5}
$$

For a step of $Z$ alone interchange arrays and indices, using **the same** $a_{ij,l}$ at the departure pair. Superscripts on spatial quantities specify the array.

Here are details of the finite-difference cancellation in (5). Fix $R=U_i$, set $L=U_{i-1}$, $B=Z_j$, and use $x=q(L,R)$, $z=q(R,B)$. For component $l$ form
$$
G(x,z)=q_l(R-f(R)+f(L),B)-q_l(R,B)+F_l(R,B)-F_l(L,B).
$$
For $x=0$ this vanishes for all $z$. For $x=x_k e_k,\ z=z_k e_k$ it vanishes by the two line identities, since $R-f(R)+f(L)$ is on the same line. First bound
$G(x,z)-\sum_k G(x_k e_k,z)$ by $C\sum_{k<r}|x_k x_r|$ via mixed differences at fixed $z$. Next
$$
|G(x_k e_k,z)-G(x_k e_k,z_k e_k)|
 \le C |x_k|\sum_{r\ne k}|z_r|
$$
by integrating the mixed derivatives in $x_k$ and the transverse $z$ variables, using $G(0,\cdot)=0$. This proves the signed estimate without any products of two $z$ components alone. Positivity of both transport coefficients gives (5), even across a change of sign. Antisymmetry of $q$ and symmetry of $\sigma$ prove the other update.

## 3. Paying for repeated encounters

Choose $0<\rho<1$ sufficiently close to one that $\rho^{-1}-1\le g/2$. Write $d_z=c_\rho\rho^{|z|}$ on $\mathbb Z$ with $\sum_z d_z=1$, $P(z)=\sum_{m\ge z}d_m$. For $l>k$ put $P_{lk}(z)=P(z)$ and for $l<k$ put $P_{lk}(z)=P(-z)$. If $X,Y$ are independent Bernoulli jumps with probabilities $a,b$ in the respective speed intervals $l,k$, then
$$
\mathbb E P_{lk}(z+X-Y)-P_{lk}(z)\le -c\,d_z,\qquad c=g/2.
\tag{6}
$$
For $l>k$ the left side is $-a(1-b)d_z+(1-a)b d_{z-1}$. Use $d_{z-1}\le d_z/\rho$ and $a-b\ge g$. Exchanging the roles gives the other order. Also, changing the argument by one changes $P_{lk}$ by at most $\rho^{-1}d_z$. The jumps in (6) are a way of multiplying two conservative transport formulas.

For each grid separately define
$$
Q=\sum_{l>k}\sum_{i,m}w_{il}w_{mk} P(i-m),\qquad
J=\sum_{l>k}\sum_{i,m}w_{il}w_{mk} d_{i-m}.
$$
Then $0\le Q\le V^2$, $D\le C_\rho J$ because $D$ involves only displacements $0,\pm1$, and $D\le C V^2$. Let $\widetilde w$ denote the nonnegative transport in (4) without the error. It has total mass $V$. By expansion of the two transports and (6),
$Q(\widetilde w)\le Q-cJ$. The total mass of the nonnegative error majorant in (4) is bounded by $C D$, so
$$
 V'\le V+C_0 D,\qquad
 Q'\le Q-cJ+C_1(V+D)D\le Q-c_0 D
\tag{7}
$$
for some $c_0>0$ whenever $V$ is sufficiently small. Here the last inequality follows by first fixing $\rho$ and then the allowed size of $V$. In particular $V+(C_0/c_0)Q$ does not increase.

For clarity, the resulting induction is local in state space and global in time. Cell averaging gives $V(0)\le C V_0$ by the BV translation inequality. The initial array is summable on each fixed grid. Each finite iterate remains summable by (1) and local Lipschitz continuity, so it tends to zero at both ends and its supremum is bounded by its total variation. Choose an inner ball so a single update of states there stays inside the coordinate neighborhood. If $V_0$ is small enough, the nonincreasing functional keeps $V$ below the threshold in (7) and the states in the inner ball, by induction. Hence on either grid
$$
\sup_n V(n)\le C V_0,\qquad
\sum_{n\ge0}D(n)\le C V_0^2,\qquad
\|U_h^{n+1}-U_h^n\|_1\le C h V_0 .
\tag{8}
$$
The last estimate follows directly from the flux differences. These bounds allow infinitely many spatial jumps.

## 4. Weights for a finite comparison

At a pair of array times put
$$
B^U_l(i)=\sum_{m,k\ne l}w^U_{mk}P_{lk}(i-m),\quad
L^U_l(i)=\sum_{m,k\ne l}w^U_{mk}d_{i-m},
$$
where $m$ ranges over all cells and $k$ over families different from $l$. Use the same definitions for $Z$. Set
$$
W_l(i,j)=1+K\big(B^U_l(i)+B^Z_l(j)\big)+M(Q^U+Q^Z).
\tag{9}
$$
Constants $K,M$ are fixed below. We can then decrease the allowed $V_0$ to have $1\le W\le 2$ at all times.

For a step of $U$, fix $i,j,l$ and take $X$ Bernoulli with parameter $a_{ij,l}$. In $W'$ the entire array $U$ has been updated deterministically. Equation (4) followed by (6) gives
$$
\mathbb E B^{U'}_l(i+X)\le B^U_l(i)-c L^U_l(i)+C_2 D^U .
$$
Indeed at each old $m,k$ average independently over the spatial wave jump of probability $b^U_{mk}$. The error at the new sites has total mass at most $C_2D^U$. We also have
$$
|B_l^{U'}(i+1)-B_l^{U'}(i)|\le C_3(L_l^U(i)+D^U)
$$
by the one-step difference of $P_{lk}$ and comparability of adjacent $d$'s. Thus
$$
\begin{aligned}
\mathbb E W'_l(i+X,j)&\le W_l(i,j)-Kc L^U_l(i)-(M c_0-K C_2)D^U,\\
|W'_l(i+1,j)-W'_l(i,j)|&\le K C_3(L_l^U(i)+D^U).
\end{aligned}
\tag{10}
$$
In particular the global $Q$ terms pay for the waves newly generated in the weights. Discarding the $D^U$ term in the first line before using the second would lose part of this control.

Take $R_\epsilon(z)=e^{-|z|/\epsilon}/(2\epsilon)$ and on cells $I_i=[ih,(i+1)h)$, $J_j=[js,(j+1)s)$ write
$$
R_{ij}=(hs)^{-1}\int_{I_i}\int_{J_j}R_\epsilon(x-y)\,dy\,dx,\qquad
\Phi(U,Z)=hs\sum_{i,j,l} R_{ij}p_{ij,l}W_l(i,j).
\tag{11}
$$
The marginals are $\sum_j s R_{ij}=\sum_i h R_{ij}=1$. All sums in $\Phi$ are finite in absolute value by summability. We assume $\epsilon\ge A_0\max(h,s)$ with $A_0$ a sufficiently large fixed constant. In particular $|\Delta R|=|R_{i+1,j}-R_{ij}|\le (e^{h/\epsilon}-1) R_{ij}$.

To transport the product in (11), write $W'_+=W'_l(i+1,j)$, $W'_0=W'_l(i,j)$, $a=a_{ij,l}$. The exact identity is
$$
\mathbb E[R_{i+X,j}W'_l(i+X,j)]
=(R_{ij}+a\Delta R)\mathbb E W'_l(i+X,j)
+a(1-a)\Delta R (W'_+-W'_0).
$$
Choose $M$ so $M c_0-K C_2\ge Kc$. Choose $A_0$ so that $e^{-1/A_0}\ge 3/4$ and $C_3(e^{1/A_0}-1)\le c/4$. By (10), the last display is at most
$$
R_{ij}W_l(i,j)+a\Delta R\, W_l(i,j)
 -\tfrac12 Kc R_{ij}(L^U_l(i)+D^U).
\tag{12}
$$
This handles the correlation between the shift of the kernel and the shift of the weight.

Apply (5), multiply by the new weights and by the kernel, and sum. The part transported from $i,j,l$ is bounded by (12) times its old mass. The error involving $w^U_{ik}p_{ij,r}$ costs at most $C_4\sum_r L^U_r(i)p_{ij,r}$ before multiplication by $hsR_{ij}$, since $d_0>0$ and $W'\le 2$. The remaining error costs $C h D^U$ by the marginals. Take $Kc/2\ge C_4$, with $C_4$ calculated using the bound 2. The choices are consistent in the order $K,M,A_0$, then smaller data. With $G_{ij}=\sum_l a_{ij,l}p_{ij,l} W_l(i,j)$ we obtain both estimates
$$
\begin{aligned}
\Phi(U',Z)-\Phi(U,Z)&\le hs\sum_{ij}G_{ij}(R_{i+1,j}-R_{ij})+C h D^U,\\
\Phi(U,Z')-\Phi(U,Z)&\le hs\sum_{ij}G_{ij}(R_{i,j+1}-R_{ij})+C s D^Z .
\end{aligned}
\tag{13}
$$
In particular all coefficients on the right are evaluated at the old pair of arrays. The weights in the unchanged grid do not shift in each respective update.

## 5. The spatial remainder on unrelated grids

Let $G(x,y)=G_{ij}$ on $I_i\times J_j$. The jump in the first variable has a majorant independent of the second variable,
$$
|G_{ij}-G_{i-1,j}|\le E_i,\qquad
 E_i=C\left(\sum_k w^U_{ik}+\sum_{m,k} d_{i-m}w^U_{mk}\right),\qquad
\sum_i E_i\le C V_0.
\tag{14}
$$
Indeed $a_{ij,l}p_{ij,l}$ is uniformly bounded and Lipschitz as a function of the two states. In the weights only $B^U_l$ varies with $i$, with increments bounded by the second sum up to a constant. This uniform majorant is important when integrating over the entire line in $y$.

Divide the two inequalities (13) by $h$ and $s$ respectively and add. The spatial term is exactly
$$
\iint G(x,y) B'(x-y)\,dx\,dy,\qquad
 B(z)=\frac1h\int_0^h R_\epsilon(z+v)\,dv
       -\frac1s\int_0^s R_\epsilon(z-v)\,dv .
$$
In fact $B'$ is the sum of the forward difference quotient of $R_\epsilon$ with step $h$ and its reverse-direction quotient with step $s$. The **cell averages** in (11) ensure this identity without a quadrature error. The BV translation estimate gives
$\|B\|_1\le (h+s)\|R_\epsilon'\|_1/2=(h+s)/(2\epsilon)$.
Integration by parts in $x$ now bounds the absolute spatial term by
$\sum_i E_i \int |B(ih-y)|\,dy\le C V_0 H/\epsilon$.
There are no boundary terms because $G$ is bounded and $B$ decays. The jump sum is absolutely integrable by (14), and the original integrals are absolutely convergent by the cell marginals and integrability of the arrays. Thus
$$
\frac{\Phi(U',Z)-\Phi(U,Z)}h+\frac{\Phi(U,Z')-\Phi(U,Z)}s
 \le C V_0 H/\epsilon+C(D^U+D^Z).
\tag{15}
$$

## 6. From separate steps to the same time

Start with both initial arrays. At each trial independently advance $U$ one step with probability $p=s/H$, otherwise advance $Z$ one step. Let $(n_r,m_r)$ be the step counts after $r$ trials. With $\delta=hs/H$ the conditional mean increment of $\Phi$ is $\delta$ times the left side of (15). For $N=\lfloor t/\delta\rfloor$ the interaction errors satisfy
$$
\begin{aligned}
\delta\sum_{r<N}\mathbb E D^U(n_r)
&=h\,\mathbb E\sum_{r<N}\mathbf 1_{\{n_{r+1}=n_r+1\}} D^U(n_r)\\
&=h\,\mathbb E\sum_{n<n_N}D^U(n)\le C h V_0^2 .
\end{aligned}
$$
The first equality conditions on the past. It avoids charging a single time slice for every trial spent there. The same reasoning with $s$ applies to $Z$. Hence
$$
\mathbb E\Phi(U_h^{n_N},U_s^{m_N})
\le \Phi(U_h^0,U_s^0)+ C V_0 tH/\epsilon+C H V_0^2 .
\tag{16}
$$

For two cell functions write $I(U,Z)=\iint R_\epsilon(x-y)|U(x)-Z(y)|\,dx\,dy$. The bounds on $q,W$ give $I\asymp\Phi$, and
$$
\big| I(U,Z)-\|U-Z\|_1\big|\le \epsilon\,\operatorname{TV}(Z)
$$
by translation and $\int |z|R_\epsilon(z)\,dz=\epsilon$. Cell averaging has initial $L^1$ error at most the mesh times $V_0$, by integrating the oscillation on each cell. Thus $\Phi(U_h^0,U_s^0)\le C V_0(H+\epsilon)$ and (16) controls the expected distance at the two random times.

Both times have mean $N\delta$, within $\delta$ of $t$. The variances of $hn_N$ and $sm_N$ are $h^2Np(1-p)\le th$ and $s^2Np(1-p)\le ts$. Estimate (8) therefore allows replacement of the random counts by $\lfloor t/h\rfloor,\lfloor t/s\rfloor$ at total expected $L^1$ cost at most $C V_0(H+\sqrt{tH})$. The distance at these fixed counts is deterministic. We conclude
$$
\|U_h^{\lfloor t/h\rfloor}-U_s^{\lfloor t/s\rfloor}\|_1
 \le C V_0\big(H+\sqrt{tH}+\epsilon+tH/\epsilon\big).
$$
Take $\epsilon=A_0 H+\sqrt{tH}$ to prove (2), including times shorter than one step.

## 7. Identification and scope

For fixed $h,t$, send $s$ to zero. The hypotheses of Bressan and Jenssen [1, §2.3, Theorem 2 and (13)] hold by the speed normalization, straight integral curves, integrable small-BV data and the conservative update (1). Their convergence identifies the limit with the standard Riemann semigroup. Even local convergence suffices by applying (2) on bounded intervals and then increasing the intervals to the line. If the other mesh uses the within-step Riemann solution, the difference from its last array is at most $C s V_0$ by the argument below.

Inside a time step of length $h$, all waves from each interface stay in the cell to its right up to the next projection. The strength sum of the local Riemann fan is bounded by $C|U_i-U_{i-1}|$ by the smooth local wave coordinates (or the inverse function theorem for the ordered composition of the straight family curves). Indeed the derivative at zero strength has the eigenvectors as columns, and on a single line the scalar flux has nonzero second derivative locally by genuine nonlinearity. Thus the $L^1$ distance from the starting array at any such time is at most $Ch\sum_i |U_i-U_{i-1}|\le Ch V_0$. This also covers the left limit just before projection. The triangle inequality proves (3).

The estimate concerns the conservative, strictly upwind, equal-step setting of PC-3141. For curved fields the zero defect for a single family in Section 2 no longer follows. General systems, other discretizations and the sharpness of the rate are outside this claim.

## References

1. A. Bressan and H. K. Jenssen, [Convergence of the Godunov scheme for straight line systems](https://www.researchgate.net/publication/228682835_Convergence_of_the_Godunov_Scheme_for_Straight_Line_Systems), [preprint 2000-009](https://www.math.ntnu.no/conservation/2000/009.html), §§2–4. Theorem and equation numbers refer to the preprint.
2. A. Bressan and T. Yang, [On the convergence rate of vanishing viscosity approximations](https://bpb-us-e1.wpmucdn.com/sites.psu.edu/dist/c/168431/files/2023/07/AB-TY-viscrate.pdf), concluding discussion of the Godunov question. See also the [2003 version](https://arxiv.org/pdf/math/0307141).
3. F. Leotta, [Conditional a priori error estimates of finite volume and Runge-Kutta discontinuous Galerkin methods with abstract limiting for hyperbolic systems of conservation laws in 1D](https://arxiv.org/pdf/2506.13221), Theorem 2.2.

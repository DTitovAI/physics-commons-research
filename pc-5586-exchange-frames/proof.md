# Sharp one-electron exchange bounds from spatial classes and angular moments

## Scope

We prove several sufficient conditions for the sharp one-electron bound in [PC-5586](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5586). These include arbitrarily many coupled occupied orbitals. We also prove a limitation of the angular construction. The unrestricted sharp constant remains open here.

Let $n$ be the occupied rank. For orthonormal spinors $\psi_i$, form the positive matrix
$$
 A_{ij}(x)=\sum_\sigma\overline{\psi_i(x,\sigma)}\psi_j(x,\sigma),\qquad
 \int A=I,\qquad \operatorname{tr}A=\rho .
$$
For scalar $g$ write $D(g)=\frac12\iint g(x)g(y)/|x-y|\,dx\,dy$ and for Hermitian fields use $D_{\rm tr}$ with $\operatorname{tr}(A(x)A(y))$ in the numerator. Direct expansion gives $-E_x=D_{\rm tr}(A)$. These are positive quadratic forms also on signed real functions and Hermitian fields (Coulomb positivity in an orthonormal real basis). The integrals are finite by interpolation and Hardy–Littlewood–Sobolev. We use only the defining scalar bound
$$
 D(g)\le C_1(\int g)^{2/3}\int g^{4/3}\qquad (g\ge0). \tag{1}
$$
Here $C_1$ is the sharp one-electron constant, with no numerical rounding. The scalar result applies since any unit density is realized by its square root in one spin channel. Put $p=4/3$.

## 1. An arbitrary-rank theorem

Suppose that on a partition into finitely many spatial classes the field has the form
$$
 A(x)=\rho(x)P_i,\quad P_i^2=P_i,\quad \operatorname{tr}P_i=1,\quad
 p_i=\int_{\text{class }i}\rho>0.
$$
Thus $\sum p_iP_i=I$, $p_i\le1$. The directions may be complex and nonorthogonal. If
$$
 p_i+p_j\ge1 \quad\text{whenever }i\ne j,\quad\operatorname{tr}(P_iP_j)>0, \tag{2}
$$
then
$$
 D_{\rm tr}(A)\le C_1\int\rho^p. \tag{3}
$$
In particular this holds for **every frame with at most $n+1$ classes**, since $\sum(1-p_i)\le1$. It also holds with up to $2n$ classes of mass at least $1/2$. No restriction on the spatial sets or their relative scales enters (2).

**Proof.** Write $u_i=\rho{\bf1}_i/p_i$, a unit density. Let $H_{ij}=p_i p_j\operatorname{tr}(P_iP_j)$, with diagonal $p_i^2$ and row sums $p_i$. For every edge with $H_{ij}>0$ choose $b=b_{ij}\in[1-p_j,p_i]$, $b_{ji}=1-b$. These parameters are strictly between zero and one because an incident vertex has $p_i<1$. Expand the sum of scalar energies
$$
 \sum_{i<j:H_{ij}>0}\frac{H_{ij}}{b_{ij}b_{ji}}
 D(b_{ij}u_i+b_{ji}u_j)
   +\sum_i c_i D(u_i),\qquad
 c_i=p_i^2-\sum_{j\ne i} H_{ij}\frac{b_{ij}}{1-b_{ij}} . \tag{4}
$$
Zero edges are omitted. Cross and diagonal coefficients give exactly $D_{\rm tr}(A)$. Also $c_i\ge0$ by $b_{ij}\le p_i$ and $\sum_{j\ne i}H_{ij}=p_i(1-p_i)$, with isolated vertices handled directly. By (1) and the disjoint supports, the coefficient multiplying $C_1\int u_i^p$ in the upper bound is
$$
 p_i^2+\sum_{j\ne i}H_{ij}R(b_{ij}),\qquad
 R(b)=\frac{b^{1/3}-b}{1-b}=1-\frac{1}{1+b^{1/3}+b^{2/3}} .
$$
Since $R$ increases, this is at most $p_i^p$. This proves (3).

More generally (4) gives the result whenever the chosen edge parameters make every $c_i\ge0$ and the displayed coefficient at most $p_i^p$. Condition (2) is only a simple local way to meet both budgets.

**Examples and sharpness.** Given any unit vectors $v_i$ forming such a weighted tight frame, choose arbitrary unit densities $u_i$ on disjoint supports and use rows $\sqrt{p_i u_i}\,v_i^*$ in one spin channel. The occupied columns are orthonormal. At any rank the first $n$ rows of the $(n+1)$-point Fourier unitary give a regular simplex after column normalization, with $p_i=n/(n+1)$ and all pair overlaps nonzero. Two orthonormal bases with weights $1/2$ also work regardless of relative rotation. The full class includes orthogonal cells with one electron each. Putting compact approximants to a scalar extremizer on disjoint translates attains the constant in the limit at every rank. The constant need not be optimal on each smaller subclass.

## 2. A test allowing varying directions at arbitrary rank

Partition space into finitely many positive-mass sets, without assuming constancy. Put
$$
 B(x)=\rho(x)B_i,\quad B_i=p_i^{-1}\int_i A,\quad
 h_i=p_i\operatorname{tr}(B_i^2).
$$
Assume $h_i\ge1/2$. Let
$$
 \beta=\max_i\frac{h_i+(1-h_i)(2^{2/3}-1)}{p_i^{1/3}},\quad
 \delta=\left\|\int |A-B|\right\|_{\rm op},\qquad
 d=\frac{\int(\operatorname{tr}|A-B|)^p}{\int\rho^p}.
$$
The absolute value inside the integral is spectral. Then
$$
 \sqrt{\frac{D_{\rm tr}(A)}{C_1\int\rho^p}}
 \le \sqrt\beta+\left(\frac{C_0}{C_1}\delta^{2/3}d\right)^{1/2},
 \quad C_0=\tfrac32(4\pi/3)^{1/3}. \tag{5}
$$
In particular the sharp bound holds whenever the right side is at most one.

Indeed $H_{ii}=p_i h_i$ for the averaged matrices and the row sums stay $p_i$. Use (4) with $b_{ij}=1/2$ and diagonal correction $p_i h_i-p_i(1-h_i)$. The resulting constant for $B$ is $\beta C_1$. Here $h_i\le p_i$ and $\beta\le1$ by the chord inequality for $x^{1/3}$ on $[1/2,1]$, strict if all $1/2<p_i<1$.

For $F=A-B$, $\operatorname{tr}(F(x)F(y))\le\operatorname{tr}(|F(x)||F(y)|)$ by spectral expansion. Set $r=\operatorname{tr}|F|$ and $H(x,y)=\operatorname{tr}(|F(x)||F(y)|)$. Then $H\le r(x)r(y)$ and $\int H(x,y)dy\le\delta r(x)$. For any $\lambda>0$ subtract $\lambda(r(x)^{1/3}+r(y)^{1/3})$ from the kernel. The removed term costs at most $\lambda\delta\int r^p$. With $x',y'$ equal to $\lambda |x-y|$ times the respective cube roots, use
$$
 (x'y')^3(1-x'-y')_+
 \le (x')^6(1-x')_++(y')^6(1-y')_+ . \tag{6}
$$
Just use the larger of $x',y'$. Radial integration gives the remainder at most $(2\pi/3)\lambda^{-2}\int r^p$, since $\int_0^1 t(1-t)\,dt=1/6$. Optimize in $\lambda$ and apply the triangle inequality for the Coulomb norm. This deliberately coarse bound only estimates the perturbation. It uses the positive-part method of [Lewin, Lieb and Seiringer](https://arxiv.org/abs/2203.12473) and [Li, §II](https://arxiv.org/abs/2612.19596).

For instance start at the simplex with $n\ge2$ and at every point apply to its directions a small unitary depending on an internal coordinate of each class, with the same distribution under each $u_i$. Then $\int A=I$ still holds, while $\beta$ stays strictly below one and $\delta,d$ tend to zero. Thus (5) includes genuine continua of noncommuting directions. This also illustrates the distinction between a finite partition and a finite set of rays.

## 3. A different condition using only an angular moment

See [angular.md](angular.md) for the weighted projection theorem. It includes complex rank three and real ranks three and four without any spatial partition. It also bounds the reach of one natural extension of that proof.

## 4. Overlapping densities and block sums

In §1 the same conclusion holds if $A=\sum_{i=1}^s \rho_i P_i$ with $\rho_i\ge0$, $\rho=\sum\rho_i$ and $p_i=\int\rho_i$ satisfying (2). The densities may overlap arbitrarily. To see this, partition each cube of a mesh of side $\eta$ into sets with the prescribed $\rho\,dx$ masses $\int_{\text{cube}}\rho_i$. Such a split exists by absolute continuity, for instance by parallel cuts. Assign the full local density to the corresponding direction on each set. This preserves $\int A=I$ exactly. Each resulting field satisfies (3) by §1, and as $\eta\downarrow0$ these fields converge distributionally to $A$ by uniform continuity of compactly supported tests and the matched masses on each cube. They are bounded in $L^{6/5}$ by $\rho$ and hence converge weakly there. Coulomb energy is weakly lower semicontinuous by positivity and continuity on $L^{6/5}$, giving (3). This step avoids replacing $(s+t)^p$ by $s^p+t^p$ on overlapping regions.

Finally, in a fixed common block decomposition of $A$, each block integrates to its identity. For block-diagonal $A$, one may use the different tests separately on each block and then sum since $D_{\rm tr}$ adds over blocks and $\sum_b \rho_b^p\le(\sum_b\rho_b)^p$. A generic matrix field need not have such a common decomposition.

# Finite instability tests for the two scales

## 6. Small nuclear charges

We develop the number-conserving construction of [Jinghong Han, Sections 1–5](https://github.com/youn34756-ship-it/PC-289-F12/blob/5c3aa3f13faee4d9bcdb4e8a7ea6572b039c31c9/PC-000597/PROOF.md). Two choices matter for the exponent. Use the first-order kinetic energy orbital by orbital, and centre the Coulomb calculation on the **actual** mean density. Estimating the kinetic energy of the entire state by a single square root, or bounding all direct terms separately, loses powers in a simultaneous limit.

Let $N=q$ and use the normalized alternating determinant in the $N$ spin labels, times a symmetric spatial function. Choose a fixed smooth compactly supported real normalized orbital $u$ equal to $b>0$ on the unit cube, and a smooth normalized real $v$ supported strictly inside it with zero integral. With $K=L^3$ congruent cubes of side $1/L$ and lower corners $r_j$, put $v_j(x)=L^{3/2}v(L(x-r_j))$. These orbitals and $u$ are orthonormal, and for $j\ge1$
$$
 X_j=D(uv_j,uv_j)=b^2 L^{-2}D(v,v)>0,\qquad \sum_j X_j=c_0 L .
$$
Here $L$ is a positive integer. Assume $N\ge16K$. In normalized bosonic occupation notation take
$$
 \psi=(1+a^2)^{-K/2}\sum_{S\subset\{1,\ldots,K\}}(-a)^{|S|}
 \big|N-2\#S,\,2\,1_{\{1\in S\}},\ldots,2\,1_{\{K\in S\}}\big\rangle,\qquad a=1/2 .
$$
The excited occupations $n_j$ under squared coefficients are independent with $\mathbb P(n_j=2)=1/5$. Put $n_0=N-\sum_{j\ge1}n_j$. The one-particle matrix is diagonal since a single move changes an excited parity. Thus
$$
 T\le C(N+K L),\quad \rho=\mathbb E\rho_n,\qquad
 \rho_n=n_0u^2+\sum_{j\ge1} n_j v_j^2 ,
$$
since each excited kinetic expectation is $L\langle v,|p|v\rangle$. We use $A=0$.

For clarity the direct part of the repulsion on a fixed occupation is
$\tfrac12 D(\rho_n,\rho_n)-\tfrac12\sum_i n_i D(u_i^2,u_i^2)$, where $u_0=u$, $u_j=v_j$. This counts ordered distinct particles with the factor $1/2$. After subtracting $\tfrac12 D(\rho,\rho)$ the direct contribution is at most
$$
 \tfrac12\mathbb E D(\rho_n-\rho,\rho_n-\rho)
 =\tfrac12\sum_{j\ge1}\operatorname{Var}(n_j) D(v_j^2-u^2,v_j^2-u^2)
 \le C K L. \tag{12}
$$
Here we used independence, scaling of $D(v_j^2,v_j^2)$, and the fixed $D(u^2,u^2)$. In particular no $K^2$ term remains.

The other terms are
$$
 \sum_{j\ge1} X_j
 \left[\mathbb E n_0n_j+\operatorname{Re}\langle (a_j^\dagger)^2 a_0^2\rangle\right]. \tag{13}
$$
Indeed exchange between distinct excited modes vanishes by disjoint supports. A nondiagonal change preserving every excited parity can only transfer a pair. Between two excited modes its coefficient also vanishes by disjoint supports. For $0,j$ the two exchange orders give one $X_j n_0 n_j$, and the two pair orders give one real part after the factor $1/2$. The creation operators in (13) act on normalized occupations with the usual square-root coefficients.

Bound $\mathbb E n_0n_j\le 2N/5$. In the pair term sum over the subsets not containing $j$, pairing each with its enlargement by $j$. The coefficients have opposite signs with ratio $-a$, and the matrix element is $\sqrt{2 n_0(n_0-1)}\ge\sqrt2(N-2K)$ on the smaller subset. Its squared-coefficient mass summed over such subsets is $4/5$. The bracket in (13) is at most
$$
 2N/5-(2\sqrt2/5)(N-2K)\le -N/16 .
$$
Together with (12) this yields
$$
 T\le C_1(N+L^4),\qquad \mathcal I\le C_2 L^4-c_2 N L . \tag{14}
$$
For all sufficiently large $N$, take $L=\lfloor N^{1/4}\rfloor$. Then $N\ge16K$, $T\le C_3 N$ and $\mathcal I\le-c_3 N^{5/4}$. This also establishes that the exponent in [the bound on indirect energy](proof.md) cannot decrease.

For the theorem at **all** $N\ge1$, enlarge the constants on the finite initial interval by using the pure product $u^{\otimes N}$ with spin determinant. It has $\mathcal I=-N D(u^2,u^2)/2$ and kinetic energy proportional to $N$. Consequently $T+\alpha\mathcal I<0$ as soon as $q\alpha^4$ is sufficiently large. Take any $M$ and sample independent nuclear positions from $\rho/N$, with charges $N/M$. These positions are almost surely distinct and the expected total energy equals
$$
 T+\alpha\mathcal I-\frac{\alpha}{2M}D(\rho,\rho)<0 .
$$
All terms are integrable. Thus some fixed configuration works and $M$ may be as large as desired. This supplies part 2 with finite data, without assuming an infinite-volume energy formula.

## 7. A charge cap

Here is a direct check of the other instability scale. Again take $N=q$, spin determinant and spatial product. Choose a real normalized smooth compactly supported one-dimensional function $g$ whose square is bounded below on an interval of positive probability mass, and $u(x)=\prod_{\ell=1}^3 g(x_\ell)$. Put $m=\lceil(N/Z)^{1/3}\rceil$ and $M=m^3$. If $q\alpha^3 Z^2$ is sufficiently large and $\alpha Z\le2/\pi$, then $N/Z=q\alpha^3 Z^2/(\alpha Z)^3$ is sufficiently large. Thus $Z/8\le z=N/M\le Z$.

Split each line into $m$ equal-probability quantile intervals for $g^2$. Put a nucleus of charge $z$ independently in each product cell, distributed according to the normalized restriction of $u^2$. The mean charge is exactly $\rho=N u^2$. Writing $\rho_j$ for its restriction to cell $j$, the expected energy is
$$
 N\langle u,|p|u\rangle
 -\tfrac{\alpha N}{2}D(u^2,u^2)-\tfrac{\alpha}{2}\sum_j D(\rho_j,\rho_j).
$$
The last subtraction is the missing within-cell nuclear self term. At least $c m$ quantile intervals per axis lie entirely inside the interval of lower bounded density, each of length at most $C/m$, when $m$ is sufficiently large. Consequently the sum is at least $c m^4 z^2\ge c' N^{4/3} Z^{2/3}$. This makes the energy negative for $q\alpha^3 Z^2$ sufficiently large. The positions are almost surely distinct, proving part 3. All constants above are independent of $\alpha,q,Z$.

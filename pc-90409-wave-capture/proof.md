# A sharp gap-cap law for heaving arrays

Denis Titov · Independent researcher · [Physics Commons PC-90409](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90409)

## 1. Statement

Measure distances in inverse wavenumbers. Use the phased controls, $|a_j|\le1$, and the objective
$$
 P(t)=\sum_{j=0}^{n}a_j e^{itx_j},\qquad
 W=2\Re P(0)-\frac1\pi\int_0^2\frac{|P(t)|^2}{\sqrt{t(2-t)}}\,dt.
$$
Let $x_0=0$, $x_n=L$, with gaps in $[a,b]$, where $0<a<\pi<b<\infty$. Suppose $L\to\infty$, $n/L\to\rho$ with $1/b<\rho<1/a$. Define
$$
 p=\min\left(1,\frac{\rho-1/b}{1/\pi-1/b}\right).
$$
Then the maximum over all layouts and controls satisfies
$$
 \lim\frac{M}{\sqrt{L\log L}}=\sqrt{\frac{2(1+p)}{\pi}}. \tag{1}
$$
In particular $a=\pi/2$, $b=3\pi$, $L=2\pi n$ give $p=1/4$ and **$\sqrt{5/(2\pi)}$**. This is the leading term. No finite-array optimality of two sections follows.

There is also a necessary condition. For $p<1$, along any sequence attaining the leading value, at least $((1-p)/b-o(1))L$ interior stations have **both** neighboring gaps $b-o(1)$ and $|a_j|\le L^{-1/4+o(1)}$, with uniform errors on the selected sets. This is at least $(1/2-o(1))n$ stations for the problem.

**Dependence on prior work.** [Zhang and Cui, note attached to #3651](https://github.com/DelicateNorman/wave-array-spacing/blob/8a64d7cf625616ed4334ad1ab836986d1aac8a6a/proof.md) give the proposed lower bound, the endpoint method and a matching upper bound under macroscopic section hypotheses. My new step is the length estimate below, which works even when gaps change at every station. The [endpoint argument](edge.md) spells out the transfer and the lower construction adapted from their note, including the general density and gap constants.

## 2. Two boundary fields

Put $T=\log L$, $F(u)=P(u/L)/\sqrt L$ and
$$
 E=\frac1{\pi\sqrt L}\int_0^2\frac{|P(t)|^2}{\sqrt{t(2-t)}}\,dt.
$$
First take $E\le\sqrt T$. On the physical length scale use
$$
 f(z)=\sum_j\frac{a_j}{z-x_j},\quad
 g(z)=\sum_j\frac{a_j e^{2ix_j}}{z-x_j},\quad
 D(z)=f(z)-e^{-2iz}g(z)=i\int_0^2 P(t)e^{-itz}\,dt.
$$
In particular the apparent poles in $D$ cancel. On every strip $|\Im z|\le 2$, Plancherel in the horizontal coordinate gives
$$
 \sup_{|y|\le2}\int_{\mathbb R} (|D(x+iy)|^2+|D'(x+iy)|^2)\,dx
 \le C\sqrt{LT}. \tag{2}
$$
This uses $\sqrt{t(2-t)}\le1$ and bounded $t$. Throughout, constants can depend on the fixed spacing bounds.

We will choose a single amplitude scale $\epsilon=L^{-1/4+o(1)}$ just above the radiation error, with $\epsilon\ge L^{-1/4+\eta}$, $\eta=(\log T)^{-1/4}$. Write
$$
 U=f/\epsilon,\qquad V=g/\epsilon,\qquad R=D/\epsilon,\qquad B=e^{-2iz}.
$$
By (2), the squared $L^2$ norms of $R$ and $R'$ on this strip are $o(L)$, uniformly for such scales.

Define $u(H)=\frac12\log(1+|H|^2)$, $w(H)=|H|^2/(1+|H|^2)$, $s(H)=|H'|/(1+|H|^2)$ for a meromorphic field $H$. For either $H=U,V$ the following distributional identity and bound hold on the plane:
$$
 \Delta u(H)=2s(H)^2-2\pi\sum_{j:a_j\ne0}\delta_{x_j},
 \qquad \int_{\mathbb C}s(H)^2\,dA\le\pi(n+1). \tag{3}
$$
Indeed the ordinary Laplacian off the poles gives the first term. A simple pole adds the Laplacian of $-\log|z-x_j|$ with a smooth remainder. Integrating on large disks gives the bound since $H=O_L(1/z)$ at infinity. A zero coefficient makes no pole.

## 3. The flux through a thin strip

For fixed $0<\delta<1/4$ let $\chi(y)$ be a smooth increasing cutoff from 0 below $-\delta$ to 1 above $\delta$, with $0\le\psi=\chi'\le C/\delta$ and $\int\psi=1$. Take $0\le \zeta\le1$ a smooth cutoff equal to one on $|z|\le 2L$ and zero on $|z|\ge3L$, scaled from a fixed one. Put
$$
 J=\int_{\mathbb C}\zeta\psi\,\partial_y(u(U)-u(V))\,dA,\qquad
 K=\int_{\mathbb C}\zeta[\chi s(U)^2+(1-\chi)s(V)^2]\,dA .
$$
Integration by parts with (3) gives
$$
 J=2\pi N_*-2K+O(T), \qquad N_*=\#\{j:a_j\ne0\}. \tag{4}
$$
In fact the error terms involve $\partial_y\zeta$ times first derivatives of $u$ and $\partial_x\zeta$ times first derivatives of $u$. Integrate these once more onto the cutoffs. The $L^1$ norms of $\Delta\zeta$ and $\psi\,\partial_y\zeta$ are bounded and $u=O(T)$ on their supports by the elementary bound on the sums. All first derivatives at simple poles are locally integrable.

In the other direction,
$$
 J\ \ge\ 2\int\zeta\psi\,\max(w(U),w(V))\,dA-C\sqrt\delta L-o_\delta(L). \tag{5}
$$
Here and below $o_\delta(L)/L$ tends to zero at fixed $\delta$. We justify the comparison, in particular where the radiation error is large pointwise. For $A(z)=\bar z/(1+|z|^2)$ one has
$$
 |A(z)-A(w)|\le\frac{|z-w|}{\sqrt{1+|z|^2}\sqrt{1+|w|^2}} .
$$
This follows by expanding the squared difference, or by retaining two coordinates of the unit sphere under stereographic projection and dividing by two. On $|U|\ge |V|$, use $U=BV+R$, $\partial_y B=2B$. The derivative difference equals
$$
 2w(U)+\Re\big[A(U)(\partial_y R-2R)+(BA(U)-A(V))\partial_y V\big].
$$
Replace $A(U)$ in the last coefficient by $A(BV)$. After multiplying by $1+|V|^2$, the replacement costs at most $C|R|$ by the ordering of moduli. The resulting coefficient times $1+|V|^2$ has modulus
$\big||B|^2-1\big|\,|V|/(1+|BV|^2)\le C\delta$.
On $|V|>|U|$ use $V=B^{-1}U-B^{-1}R$ and reverse the subtraction. The main term is then $2w(V)$. In either case the absolute error is bounded by
$$
 C\left(|R|+|R'|+(\delta+|R|)(s(U)+s(V))\right).
$$
For terms involving $R,R'$ use (2), (3) and Cauchy–Schwarz on the part of the strip in the cutoff, keeping $\delta$ fixed. For the remaining term use $\int(\zeta\psi)^2\le CL/\delta$ and (3). This proves (5) with $C$ independent of small $\delta$.

## 4. Sorting cells without any regularity of the gaps

Partition $[0,L]$ into nearest-station intervals $I_j$ with boundaries at midpoints. Their lengths are at most $b$. The two end cells are included. We give the details for nonzero $f$, since the all-zero control is immediate.

Set $r=b+4$, $H=\sqrt T$ and remove all nearby poles with the analytic multiplier
$$
 Q_j(z)=f(z)\prod_{|x_i-x_j|\le 2H}\frac{z-x_i}{4H},
 \qquad m_j=\max_{|z-x_j|\le r}|Q_j(z)|.
$$
Zero residues are included in the product. On $|z-x_j|\le H$ the function is analytic with modulus at most $C L$. To see this bound, take each summand of $f$ separately. Its denominator is canceled or is at distance at least $H$, and the remaining factors have modulus at most one. There are $O(H)$ factors by minimum separation. On the inner disk this gives
$$
 |Q_j|\le |f|,\qquad
 |f(z)|\le m_j \exp(O(H\log H))\max(1,\operatorname{dist}(z,\{x_i\})^{-1}). \tag{6}
$$
Indeed at most one factor has numerator smaller than $a/3$. These bounds are used off the stations.

Put $\gamma=\eta^2$. Choose $\log\epsilon$ in $[(-1/4+\eta)T,(-1/4+2\eta)T]$ so that only $o(L)$ cells satisfy $|\log m_j-\log\epsilon|\le\gamma T$. Such a choice follows by averaging, since the fraction of the parameter interval covered by each test is at most $2\gamma/\eta$. Call these cells intermediate. The others are **active** above this range and **inactive** below it. These labels refer to the local field, not just to one residue. They are independent of $\delta$.

**Active cells.** Their contribution to the integral of $\zeta\psi\max(w(U),w(V))$ is at least their total length $\ell$ minus $o_\delta(L)$. In fact let $M_j(R_0)$ denote the maximum modulus of $Q_j$ on radius $R_0$ about $x_j$. Hadamard's three-circles inequality gives
$$
 \log M_j(3r)-\log m_j
 \le \frac{\log 3}{\log(H/r)}(\log(CL)-\log m_j)
 =O(T/\log T).
$$
Take a maximizing point of modulus $m_j$ on the inner disk. On the disk of radius $2r$ about that point the integral of the nonnegative function $\log M_j(3r)-\log|Q_j|$ is $O_b(T/\log T)$ by the submean inequality there. This disk contains the inner disk. Thus except on area $O_b(1/(\gamma\log T))=o(1)$ in each inner disk, $|f|\ge |Q_j|\ge\epsilon e^{\gamma T/2}$. The rectangle $I_j\times[-\delta,\delta]$ lies inside. Integrating with $\psi$ proves the assertion.

**Inactive cells.** At height one over the entire cell, (6) gives $|f|\le\epsilon e^{-\gamma T/2}$ for large $L$. Also $|a_j|\le\epsilon e^{-\gamma T/2}$ by approaching the pole, since $H\log H=o(\gamma T)$. There is one more effect: if $a_j\ne0$, nearly $\pi$ of the integral $K$ in (4) must be spent locally, in the following summed sense:
$$
 K\ge\pi\,\#\{j\ \text{inactive},\ a_j\ne0\}-o_\delta(L). \tag{7}
$$
Choose disjoint disks about these sites of radius $\min(a/4,1/2)$, and smooth translated cutoffs $0\le\tau_j\le1$ supported inside, equal to one near their centers. Test (3) with $\tau_j\chi$ for $U$ and $\tau_j(1-\chi)$ for $V$. The pole terms add to $-2\pi$. The error in twice the local weighted area relative to $2\pi$ is bounded by
$C_{a,\delta}\int_{\mathrm{disk}}(u(U)+u(V))\,dA$.
By (6), $|U|\le C e^{-\gamma T/2}/|z-x_j|$ on each disk. Also $|V|\le C(|U|+|R|)$. Use $u(z)\le|z|$, local integrability of the simple pole and Cauchy–Schwarz with (2) over the disjoint disks. The sum of the errors is $o_\delta(L)$. This proves (7) even if some residues approach zero arbitrarily fast. Exactly zero residues require no charge in (4).

## 5. Consequences of the count

Let $N_A,N_I$ count all active and inactive cells, respectively. Combining (4), (5), (7) gives
$$
 \ell\le\pi N_A+C\sqrt\delta L+o_\delta(L).
$$
Indeed only active poles and $o(L)$ intermediate poles are left. Since the choice is independent of $\delta$, take $L$ large first, then let $\delta$ decrease to zero. Thus
$$
 \ell\le\pi N_A+o(L),\qquad
 L-\ell\le b N_I+o(L),\qquad N_A+N_I\le n+1 .
$$
It follows that $\ell/L\le p+o(1)$.

Define $C(z)=\sqrt L f(Lz)$. At height $1/L$ in these scaled coordinates, $|f(Lx+i)|=O(1+\log L)$ by separation. On inactive cells we have the better bound from (6). Hence
$$
 \frac1T\int_0^1\log^+|C(x+i/L)|\,dx
 \le \frac14+\frac{\ell}{4L}+o(1). \tag{8}
$$
The [endpoint argument](edge.md) gives (1) from (8). On any subsequence with $\ell/L\to p'<p$ it gives the strictly smaller upper coefficient $\sqrt{2(1+p')/\pi}$. This includes controls normalized down from $E>\sqrt T$. The rescaling factor is bounded on sequences with positive limiting normalized capture.

Consequently along an attaining sequence with $p<1$ we have $\ell/L\to p$. All counting inequalities must be equalities to leading order. In particular $N_I/L\to(1-p)/b$ and the sum of $b-|I_j|$ over inactive cells is $o(L)$. Discard the end cells and the $o(L)$ cells where this deficit exceeds a suitably slowly vanishing positive threshold (for example the square root of the mean deficit plus $1/T$). Each other inactive cell has both gaps tending uniformly to $b$, since its length is their average. The inactive residue bound survives multiplication by the bounded rescaling factor. This proves the necessary condition.

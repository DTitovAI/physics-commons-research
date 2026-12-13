# Global uniqueness with infinitely many compressions

Use the notation and [Theorem 1](proof.md) of the signed comparison proof. Coordinates are nondimensional. A clock is a positive time scale $\tau_i\le1$.

## 1. The family

Fix $q>0$ and put $k=(\gamma-1)/2$. Let $b$ solve

$$
 b''=k b^{-\gamma},\qquad b(0)=1,\qquad b'(0)=0.
$$

Then $b$ is even and global with $b\ge1$, $(b')^2+b^{1-\gamma}=1$ and $|b'|<1$. In particular $b(s)$ grows linearly as $s\to+\infty$. Define the dimensionless numbers

$$
 \beta=\sup_{0\le y\le q} y\frac{-b'(y-q)}{b(y-q)},\qquad
 G=\max(2,\gamma)\,\beta,\qquad \mu=\frac2{\gamma-1}.
$$

For a finite or countable collection choose mutually disjoint closed intervals

$$
 [x_i-d_i(1+\tau_i b(q)),\,x_i+d_i(1+\tau_i b(q))],
 \qquad d_i>0,
$$

in a fixed bounded spatial interval. Choose bounded bulk velocities $w_i$ so the intervals $[w_i-d_i,w_i+d_i]$ are ordered in the same way, with disjoint interiors. In particular $\sum_i d_i<\infty$. Set

$$
 X_i=x_i+w_i t,\qquad R_i=d_i\tau_i b(t/\tau_i-q),
 \qquad h_i=R_i''>0,\quad s_i=R_i'/R_i .
$$

In $|x-X_i|<R_i$ set

$$
 U=w_i+s_i(x-X_i),\qquad
 B=\frac{h_i}{2R_i}(R_i^2-(x-X_i)^2),\qquad
 r=\left(\frac{\gamma-1}{a\gamma}B\right)^{1/(\gamma-1)} . \tag{6}
$$

Use vacuum outside all clouds. The initial data consist of $(r,rU)$ at $t=0$. Each radius decreases to $d_i\tau_i$ at time $q\tau_i$ and then expands forever.

**Theorem 3.** These data have the displayed global bounded physical entropy solution. It is unique among all bounded physical entropy solutions if

$$
 \liminf_{\delta\downarrow0}
 \delta^{-G}\sum_{\tau_i<\delta}d_i^{1+\mu}\tau_i=0 . \tag{7}
$$

In particular **every** choice of clocks works if $G\le1$. For any $\gamma>1$ this holds for some $q>0$. No uniform bound on the velocity gradients or their time-integrated negative parts is imposed on the competitor. The data may have infinitely many length scales, large amplitudes and unbounded variation.

## 2. The reference motion

Each moving outer interval of half-width $d_i(1+\tau_i b(q)+t)$ about $X_i$ contains the entire cloud since $|R_i'|<d_i$. Its boundaries move at $w_i\pm d_i$. Ordering keeps these intervals disjoint on each finite time interval. In (6), $U_t+U U_x=h_i(x-X_i)/R_i=-B_x$. The material coordinate $(x-X_i)/R_i$ is constant along the velocity, and $h_i\propto R_i^{-\gamma}$. Hence $B_t+U B_x=-(\gamma-1)s_i B$, giving the continuity equation.

The peak density is $C_{a,\gamma}d_i^\mu/b(t/\tau_i-q)$ since $h_i R_i=k d_i^2 b(t/\tau_i-q)^{1-\gamma}$. Mass is a fixed positive multiple of $d_i^{1+\mu}\tau_i$, by integrating $(1-y^2)^{1/(\gamma-1)}$ on $(-1,1)$. Density and velocity are bounded uniformly over the family for all times. Every finite subfamily satisfies all the stated entropy equalities by the moving-edge argument in Corollary 2. Exhausting the clouds gives convergence a.e. and in local $L^1$ of all states and extended entropy pairs by bounded convergence. The strong local initial trace follows from that of a finite subfamily and the summable bound on the omitted masses, also controlling momentum. This proves existence independently of (7).

## 3. A collar with uniform cost

Use first a finite nonempty subfamily. Suppress the index on each cloud. Its outer half-width minus $R$ is

$$
 D_c=d(1+\tau b(q)+t)-R\ge d,\qquad
 0\le D_c'=d-R'\le2d,\quad D_c''=-h.
$$

At either edge $\sigma=\pm1$, put $y=(\sigma(x-X)-R)/D_c$ on $0\le y\le1$. Extend into this collar by

$$
 U=w+\sigma(R'+D_c'y),\qquad B=-hD_c\,y(1-y)^2 . \tag{8}
$$

Then $U_x=j=D_c'/D_c\in[0,2]$ and $(\partial_t+U\partial_x)y=0$. The acceleration is $\sigma h(1-y)$. It follows that

$$
 E=3\sigma h y(1-y),\qquad
 E^2\le9(h/D_c)|B|,\qquad
 L=(j-\gamma s)B . \tag{9}
$$

This controls the required cost by $2+\gamma(-s)_++3\sqrt{h/D_c}$. In each gap between outer intervals set $B=0$ and interpolate $U$ linearly between the constant boundary velocities. The endpoints travel at exactly those velocities, so $U_t+UU_x=0$ there and $U_x\ge0$. Outside the extreme intervals use the adjacent constant velocity and $B=0$. These functions are continuous and piecewise Lipschitz, hence Lipschitz on finite strips for a fixed finite subfamily. No inverse small gap length enters the cost. The comparison density is exactly the finite collection of clouds.

For all clocks, when $t>0$,

$$
 \frac{h_i}{D_{c,i}}\le\frac{k}{\tau_i}b(t/\tau_i-q)^{-\gamma}
 \le C_{q,\gamma}/t,
$$

since $\sup_{y\ge0} y b(y-q)^{-\gamma}<\infty$. For retained clocks $\tau_i\ge\delta$,

$$
 (-s_i)_+\le\min(1/\delta,\beta/t).
$$

Thus a common majorant in (2) is

$$
 K_\delta(t)=2+C_{q,\gamma}'t^{-1/2}
        +\max(2,\gamma)\min(1/\delta,\beta/t).
$$

Integrate the constant bound on $(0,\delta)$ for the last term and use $\beta/t$ afterwards. For each $T$,

$$
 \exp\left(\int_0^T K_\delta\right)\le C_{T,q,\gamma}\delta^{-G}. \tag{10}
$$

The constants do not depend on the finite subfamily. This is the reason for using a collar wide compared with the fastest compressions.

## 4. Removing the truncation

For a competitor with the prescribed data and a finite retained set $F$ of clocks at least $\delta$, the initial relative density is zero except on omitted clouds. Those lie in the gaps or exterior of the retained outer intervals, where $B=0$. All comparing velocities are uniformly bounded. Thus their initial integrated relative cost is at most $C\sum_{i\notin F}d_i^{1+\mu}\tau_i$. By (3) and (10) the integrated cost at a.e. later time up to $T$ is at most

$$
 C_T\delta^{-G}\sum_{i\notin F}d_i^{1+\mu}\tau_i . \tag{11}
$$

Take a sequence in (7) and retain sufficiently many of the clocks above each cutoff that the omitted sum from these clocks is at most $\delta^{G+1}$. Apply (5) to get uniqueness. If $G\le1$ the expression in (7) is at most $\sum_{\tau_i<\delta} d_i^{1+\mu}$, tending to zero by summability. Since $b''\le k$, $\beta\le k q^2/4$, giving the assertion for small $q$.

**Stability under initial measurement error.** Let the global $L^1$ error in $(\rho,m)$ be at most $\epsilon\le1$ on a common bounded physical cone. Add $C\epsilon/\delta$ inside the sum in (11). In fact the energy has bounded first derivatives in the cone interior and is continuous at its vertex, so is Lipschitz there. In the retained collars at time zero, $|B|\le h_i d_i\le k d_i^2/\delta$. This loss accounts for the possibility that the perturbation puts mass in empty space. In all gas and gap regions the other coefficients are uniformly bounded. Choosing the omitted mass at most $C\delta$ and $\delta=\sqrt\epsilon$ bounds the relative cost by $C_T\epsilon^{(1-G)/2}$ for $G<1$.

On fixed compact intervals the physical $L^1$ error from the full cloud solution is therefore at most $C_{R,T}\epsilon^{(1-G)/(2p_*)}$ for $p_*=\max(2,\gamma)$. Indeed $J\ge c|\rho-r|^{p_*}$ on bounded density ranges. For $\gamma\le2$ use the positive lower bound on $H''$ there and for $\gamma>2$ scale by the larger density and use Taylor expansion near equality. Momentum is controlled by $|U||\rho-r|+\rho|u-U|$, using Cauchy–Schwarz, and the omitted clouds cost $O(\delta)$ in physical variables. If $\sup_i d_i^2/\tau_i<\infty$, the initial loss $1/\delta$ is unnecessary and $\delta=\epsilon$ gives the exponent $(1-G)/p_*$. These exponents are upper-bound guarantees with no claim of optimality.

## 5. Examples beyond an integrable compression bound

Choose at least one packet at each clock $\tau_j=2^{-j}$, $j\ge1$. At every sufficiently small $t>0$ there is a $j$ for which $q/4\le t/\tau_j\le q/2$. On that packet $(-s_j)_+\ge c_q/t$ since $b'<0$ on $[-3q/4,-q/2]$. No extension of the reference velocity can admit an integrable one-sided Lipschitz lower bound from time zero. Theorem 3 still applies for $G\le1$. For bigger $G$ one can for instance choose one packet per clock with $d_j=2^{-j(G+2)}$ to satisfy (7).

For $\gamma=3$, $b(y)=\sqrt{1+y^2}$ and elementary maximization gives $\beta=(\sqrt{1+q^2}-1)/2$. With $q=1$, $G=3(\sqrt2-1)/2<1$. The radius drops by a factor $\sqrt2$ before reexpanding, on every time scale. Arbitrary clocks work.

For $\gamma>3$, $\mu<1$. Take $G\le1$ and at clock $2^{-j}$ take $N_j=\lceil 2^{pj}\rceil$ packets of equal speed scale $d_{j,l}=2^{-j}/N_j$, with $p>(1+\mu)/(1-\mu)$. The spatial intervals and ordered velocity intervals fit by summability, for example by leaving the width of each interval again as a gap after it. For each fixed finite $t\ge0$,

$$
 \frac1{b(2^jt-q)}\ge c_{t,q}2^{-j}.
$$

The total up-and-down variation of density from this group alone is at least a positive constant times $2^{-j(1+\mu)}N_j^{1-\mu}$. The sum diverges. All clouds lie in a compact interval on each finite time horizon, so this is genuinely infinite local variation. The uniqueness estimate does not use a BV bound.

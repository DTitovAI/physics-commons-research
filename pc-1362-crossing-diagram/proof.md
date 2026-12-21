# Zero, one or two crossings of the absolute full-energy deviation at a continuous spectral edge

**PC-1362 | Denis Titov | Partial result for two interacting thermal families**

## 1. A two-temperature diagram

An early reversal of the order of two thermal relaxations can be undone arbitrarily late. We prove an exact classification for a period-two decorated Ising chain, in two versions. One uses ordinary cooling and the other heating. Within each version the Hamiltonian, observation and reversible bath are the same for all preparations. Take the thermodynamic limit first. Measure the absolute difference between the **expected total energy per bond** and its bath value. This is an observable response, not a metric on all probability laws.

Write $q$ for the increasing distance parameter on the chosen inverse-temperature branch in section 2. For every pair $0<x<y\le 3/10$, put
$$
 K(q)=\frac{q(1-4q-q^2)}{2(1+3q^2)} .
$$
The $y$ preparation starts farther away. The exact number of finite positive crossings of the absolute deviations is
$$
 {\bf1}_{K(y)<K(x)}+{\bf1}_{K(y)+K(x)<0}. \tag{1}
$$
Each is strict. Equality in either test contributes zero. In the two-crossing region the more extreme preparation first becomes closer and then becomes farther again. There is only one equality of **signed** energies in that region. The second absolute crossing compares opposite sides of equilibrium.

Every site may have an independent reset of any common rate $r>0$. The visible continuous edge is $2r$ and the entire crossing diagram and times are independent of $r$. The limiting exchange model $r=0$ has edge zero. The generic signed energy response scales as $e^{-2rt}t^{-1/2}$ with coefficient proportional to $K(q)$. At $q=\sqrt5-2$ the power changes to $3/2$. We also obtain the coefficient of the divergence of the second crossing time at one boundary of (1).

## 2. Thermal realizations

Let $\sigma=+1$ for heating and $-1$ for cooling. On an even periodic chain of length at least six put visible spins $s_i=\pm1$. Each bond $i=(i,i+1)$ carries $m_i=2$ labels for even $i$ and one for odd $i$. Each label takes four possible values. Let
$$
 w=(4-3/4096,1/4096,1/4096,1/4096),\qquad
 H_i=-{\bf1}_{s_i s_{i+1}=\sigma(-1)^i}\sum_{j=1}^{m_i}\log w_{a_{ij}},
 \qquad H=\sum_i H_i .
$$
Set $W(b)=\frac14\sum_a w_a^b$, $m(b)=(\log W)'(b)$, $m_*=m(1)$ and use bath inverse temperature 1. The preparation is Gibbs at inverse temperature $b$, with
$$
 q=\sigma\frac{W(b)-1}{W(b)+1},\qquad
 p=\frac{2q}{1+q^2},\qquad A=(p-q)/2,\qquad v=pq.
$$
Choose $b>1$ for heating and $1/2\le b<1$ for cooling. Every $0<q\le3/10$ occurs once on each branch. Indeed $W(1)=1$, $W(1/2)<7/13$, $W$ grows without bound and $m(b)>1$ throughout $b\ge1/2$. For the last assertion the probability $\pi_b$ of one of the three small labels combined under the active law is $3/(16381^b+3)$. Hence
$$
 m(b)=\log w_1-\pi_b\log 16381,\quad
 m'(b)=\pi_b(1-\pi_b)(\log 16381)^2.
$$
Use $\log w_1>1.38$, $\log 16381<14\log2<10$, $\pi_{1/2}<1/43$, $\pi_1<1/5000$. In particular $4/3<m_*<2$. Elementary log bounds are certified in [check.py](check.py).

After summing out the labels, the ratios of weights for a positive versus negative bond sign are $W(b)^{2\sigma}$ and $W(b)^{-\sigma}$ on even and odd bonds. Thus the sign means before imposing periodicity are $p,-q$. Independent signs conditioned on a total product of one give the exact finite-ring law, since every admissible word lifts to two spin configurations. Conditioning has vanishing effect on fixed sets in the limit because the product of the omitted means tends to zero. At the bath the visible spins are uniform. Conditional label draws there are independent with probabilities $w_a/4$ on active bonds and $1/4$ otherwise.

At rate one per bond swap its two spins and redraw the labels **only on the two outer adjacent bonds** from their bath conditional laws. Leave the central labels alone. The central sign is unchanged and the exchange is an involution preserving the uniform spin law. In the forward and reverse fluxes the old and new conditional weights on refreshed bonds simply trade places. Independently, at rate $r$ at every site resample its spin uniformly and redraw both adjacent label sets. These are conditional Gibbs updates. This gives a local reversible bath, irreducible for $r>0$ since every spin and every permitted label choice can be refreshed.

At $r=0$ one may include one reset clock of rate one at a single marked site to ensure finite-ring irreducibility. It disappears from the fixed-time bulk limit. Under common swaps the expected number of differing spins is at most $t$, and the expected number of affected label sets is bounded by $C(t+t^2)$ by counting updates incident to those differences. Division by the ring length proves the assertion. The limiting local evolution in all cases follows by the bounded-rate graphical construction. A dependency path of length at least $d$ has probability bounded by a tail of $\sum_{k\ge d}(Ct)^k/k!$ at fixed time.

## 3. The exact signed profile

Let $G_q(t)=\sigma(E_*-E_b(t))$ with $E$ the expected full energy per bond, so the measured deviation is $|G_q(t)|$. Define
$$
 z=2(1-\cos\theta),\qquad
 F_q(z)=\frac{(1+v)(A-v)+v(1-A)z}{(1+v)^2-vz(4-z)},
 \qquad
 I_q(t)=\frac2\pi\int_0^\pi e^{-2tz}(1-z/4)F_q(z)\,d\theta .
$$
The denominator is bounded below by $(1-v)^2>0$ and $F_q(0)=K(q)$. Then
$$
 4e^{2rt}G_q(t)=m_* I_q(t)+J(q)e^{-2t},\qquad
 J(q)=\tfrac32m_*(p+q)+R(q)[3+\sigma(2p+q)],
 \quad R(q)=\sigma(m(b)-m_*) . \tag{2}
$$

To verify this, let $C_d$ be the spin correlation at distance $d$ averaged over the two starting parities. Initially $C_{2j+1}=A(-v)^j,\ C_{2j+2}=(-v)^{j+1}$ for $j\ge0$. Resetting either endpoint kills the correlation. Removing the common factor $e^{-2rt}$, the correlations obey
$$
 \dot c_d=2(c_{d-1}+c_{d+1}-2c_d)\quad(d>1),\qquad \dot c_1=2(c_2-c_1).
$$
This follows by counting the swaps at either endpoint. An internal swap at distance one leaves the product unchanged. The even-minus-odd half difference $D$ at distance one evolves as $D=(p+q)e^{-(2+2r)t}/2$ since the two distance-two sources enter both equations with the same sum. The reflecting eigenfunctions are $\cos((d-1/2)\theta)$, with measure $2\,d\theta/\pi$ and rate $2z$. The initial transform is the real part of $(A e^{i\theta/2}-v e^{3i\theta/2})/(1+v e^{2i\theta})$, namely $\cos(\theta/2)F_q(z)$. Inversion gives $C_1=e^{-2rt}I_q(t)$. The initial sequence is summable and the bounded separation generator gives uniqueness.

The expected number of active labels per bond is $(3+\sigma(C_1+3D))/4$. After any refresh the label conditional mean of $\log w$ on an active bond is $m_*$. Without a refresh the sign is unchanged, even if the two spins have been swapped with each other, and the mean is $m(b)$. This event has probability $e^{-(2+2r)t}$, independent of the initial spins. The visible evolution ignores old labels. Combining the two contributions proves (2). The outer-only refresh is important for the coincident transient rates.

At time zero, $4G_q(0)=m_*(2p+q)+R(q)[3+\sigma(2p+q)]>0$. This increases strictly with $q$ because $R$ increases and $m_*+\sigma R=m(b)>0$. The atom $J$ is positive and strictly increasing too. For heating all its factors increase. For cooling $R<m_*/2$ since $m_*/2<1<m(b)$, so the negative term $-R(2p'+1)$ in $J'$ is smaller in magnitude than $\tfrac32m_*(p'+1)$.

## 4. Sign certificates on the full parameter triangle

Write $F_q=U_q/L_q$ by clearing factors:
$$
 U_q=C_q+B_q z,\quad L_q=V_q-P_q z(4-z),\quad
 C_q=q(1-4q-q^2)(1+3q^2),\quad B_q=2q^2(2-q+2q^2+q^3),
$$
$$
 V_q=2(1+3q^2)^2,\qquad P_q=4q^2(1+q^2).
$$
Set $N_\pm=U_y L_x\pm U_x L_y$. We use these polynomial inequalities:
$$
 N_-(1)>0,\quad \partial_z N_->0\ (0\le z\le4),\qquad
 \partial_z N_+>0\ (0\le z\le1). \tag{3}
$$
Also $F_q(z)>0$ for $1\le z\le4$. In fact (3) at $x=0$ gives positivity at 1 and $B_q>0$. For $23/100\le q\le3/10$ one further has
$$
 3F_q(z)-q\partial_qF_q(z)>0\qquad(0\le z\le4). \tag{4}
$$

Here is a finite rational certificate, including the recipe for independent replication. For $N=\sum_{i=0}^3 a_i z^i$ certify the three quadratic Bernstein coefficients of its derivative on $[0,d]$, namely $a_1,a_1+d a_2,a_1+2d a_2+3d^2 a_3$. Divide the difference tests by $y-x$, using $(x^i y^j-x^j y^i)/(y-x)=\sum_{k=0}^{j-i-1}x^{i+k}y^{j-1-k}$ for $j>i$. Map both $x,y$ independently to $(3/10)t/(1+t)$ with separate nonnegative variables, clearing degrees $(4,4)$ for the difference and $(5,5)$ for the sum. The following table gives the minimum coefficient and the coefficient of the highest bidegree.

| Polynomial | Minimum | Highest |
|---|---:|---:|
| Difference at 1 | 2240317/50000000 | 2240317/50000000 |
| Difference derivative, first | 0 | 170979681/25000000 |
| Difference derivative, middle | 0 | 129280197/25000000 |
| Difference derivative, last | 0 | 38444169/25000000 |
| Sum derivative, first | 0 | 320178303/125000000 |
| Sum derivative, middle | 0 | 17464401/12500000 |
| Sum derivative, last | 0 | 26026227/25000000 |

Positivity follows for positive arguments, including upper endpoints by leading coefficients. For (4) multiply by $L_q^2$ to obtain $3U_q L_q+q(U_q L'_q-U'_q L_q)$, primes here denoting parameter derivatives. On the indicated $q$ interval and on each of the two $z$ intervals $[0,2],[2,4]$, use $(a+bt)/(1+t)$ for a variable in $[a,b]$ and degrees $(10,3)$. Every coefficient exceeds $3/4$. All the entries are reproduced by the function response_tests in [check.py](check.py), using binomial expansion with integer and rational arithmetic. No mesh interpolation is used for these tests.

One parallel bound for the discrete energy term is
$$
 3J(q)-qJ'(q)>0,\qquad 23/100\le q\le3/10 . \tag{5}
$$
Indeed, writing $J_0=\tfrac32m_*(p+q)$, we have $qJ_0'\le J_0$ and $2J_0>11q$ since $p/q\ge200/109$. Write $S=3+\sigma(2p+q)$. In both cases $qS'\le3S$, directly for cooling and by $qp'\le p$ for heating. Hence it suffices that $S R'<11$. Here
$$
 R'=\frac{2m'(b)}{(1-q^2)m(b)} .
$$
In cooling $S\le2$ on this interval and $m'(b)<100/43$, so $S R'<2(200/91)(100/43)<11$. In heating $S\le6$ and $m'(b)<100/5000$ suffice. This proves (5).

## 5. Counting actual crossings

For the difference $G_y-G_x$ and sum $G_y+G_x$ the common exponential is harmless. By (3), if the corresponding edge value $K(y)\pm K(x)$ is nonnegative, the continuum integrand has positive sign in the interior. For the sum use also positivity of each $F$ from 1 onward. The atom has positive coefficient in both comparisons. Thus there is no finite root, including in the edge equality case.

If the edge value is negative, the continuum changes sign once, from negative to positive, at some $z_0\in(0,1)$. The discrete rate 2 is strictly above $2z_0$. After multiplying the profile by $e^{(2r+2z_0)t}$ its derivative is strictly negative by the sign on each side of $z_0$ and at the atom. The profile starts positive by section 3 and is eventually negative since any small subinterval below $z_0$ dominates the faster positive terms. Its unique root is simple.

To count absolute crossings we must exclude coincident roots. For $x\le\sqrt5-2$, $F_x$ is positive in the interior and $G_x(t)>0$ for every finite time. For $x>\sqrt5-2>23/100$, (4) and (5) imply that $G_q(t)/q^3$ is strictly decreasing for $x\le q\le y$ at any finite time. Therefore if $G_x(t)=0$, $G_y(t)<0$. Simultaneous zeros are impossible. Moreover at any root of the difference the common value is positive, by the same comparison. Thus the difference crosses before the sum when both cross. The sign of $G_y^2-G_x^2$ gives (1), including the order of the crossings. On a single curve $K(q)<0$ likewise implies one overshoot by applying the single-change argument to $U_q$, while $K(q)\ge0$ gives none.

## 6. Edge and escape law

Let $f$ be $F_q$ or a signed combination of two such functions. The substitution $z=2(1-\cos\theta)$ in the integral of section 3 gives
$$
 \mathcal I_f(t)=\frac1\pi\int_0^4 e^{-2tz}z^{-1/2}\sqrt{1-z/4}\, f(z)\,dz
 =\frac{1}{\sqrt{2\pi t}}\left[f(0)+\frac{f'(0)-f(0)/8}{4t}+O(t^{-2})\right]. \tag{6}
$$
Primes denote $z$ derivatives here. Taylor expansion on $[0,1]$ with bounded second derivative and the gamma integrals give (6), with exponentially small remainder from $z>1$. The bounds are uniform on the entire closed parameter square by the denominator bound. This proves the claimed powers since $F'_q(0)>0$ when $K(q)=0$ at positive $q$.

Fix $x=1/5$ with $K(x)=1/70$. There is a unique $y_*\in(0.265063,0.265064)$ satisfying $K(y_*)=-1/70$, since the signs bracket it and
$$
 K'(q)=\frac{1-8q-6q^2-3q^4}{2(1+3q^2)^2}
$$
is negative there. The difference has a simple crossing on both sides of $y_*$. At $y_*$ the sum is positive at every finite time. For $y>y_*$ sufficiently close, its crossing $T_2$ escapes to infinity by uniform convergence on compact time intervals. In (6) take $f=F_x+F_y$ and evaluate the zero of (2) for the sum. The exponentially small atom remains negligible after multiplication by $T_2^{3/2}$. Thus
$$
 \lim_{y\downarrow y_*}(y-y_*)T_2
 =\frac{\partial_z F_x(0)+\partial_z F_{y_*}(0)}{-4K'(y_*)}
 \in(0.070107,0.070108).
$$
The numerator is positive by (3) at the cancelling sum. [check.py](check.py) encloses the root by rational bisection and the coefficient by outward interval arithmetic. The first crossing remains finite and tends to the simple crossing at $y_*$. The signed profiles converge uniformly on each finite time interval, as do all fixed-order spectral moments by bounded spectral support and continuity, yet the eventual ordering of the absolute deviations switches. This is an asymptotic ordering result. In particular when $r>0$ the second signal can be exponentially small.

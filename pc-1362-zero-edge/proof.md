# Full-energy inverse Mpemba crossings at a gapless continuous edge

## 1. Result

This is a new case of [PC-1362](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1362). In [#370](https://github.com/OpenRSI-Foundation/physics-commons/issues/370) the continuous edge was at $16/13$. Here it is at **zero**, and no exponential multiplies either leading power. The field and the square lattice of the separate registered milestone are not treated.

We give a family of period-two, finite-state, nearest-neighbour chains. For **each** fixed $0<h<1$, one Hamiltonian and one reversible bath of inverse temperature 1 admit three colder Gibbs preparations with the following properties after taking the thermodynamic limit first.

* Their positive deficits in **full energy per bond** are initially strictly increasing in the indicated order. Every pair reverses order exactly once.
* The first two tails are $t^{-1/2}$ with different amplitudes, the second smaller. The last tail is $t^{-3/2}$ with a strictly positive coefficient.
* The criterion is microscopic. The sum of the initial separation correlations averaged over the two bond parities gives the leading edge weight. Its cancellation leaves a computable nonzero second-order term in wave number.

The dynamics can be made irreducible on every finite ring by one additional local thermal update. Bulk transport in the thermodynamic limit conserves the visible spin. We use heating, i.e. the inverse Mpemba effect, for one specified observable.

## 2. Gibbs law and reversible local dynamics

On even rings of length $L\ge 6$ place visible spins $s_i=\pm1$. Each bond $i=(i,i+1)$ has $m_i=2$ binary decorations on even bonds and $m_i=1$ on odd bonds, denoted by $a_{ij}=\pm1$. A bond is active when $s_i s_{i+1}=(-1)^i$. Its energy is
$$
 H_i=-{\bf 1}_{\rm active}\sum_{j=1}^{m_i}\log(1+h a_{ij}),\qquad H=\sum_i H_i.
$$
Decorations may be stored at the left endpoint. Define
$$
 W(b)=\tfrac12[(1+h)^b+(1-h)^b],\quad m(b)=(\log W)'(b),\qquad
 q=\frac{W(b)-1}{W(b)+1},\quad p=\frac{2q}{1+q^2}.
$$
Here $b$ is the initial inverse temperature. At $b=1$, $W=1$ and $m(1)>0$ by strict convexity of $x\log x$. Also $m'(b)>0$ by positive variance of the two log weights. As $b$ increases above 1, $q$ thus runs strictly increasingly from 0 to 1. Choose $b_1,b_2,b_3$ by
$$
 q_1=1/8,\qquad q_2=1/5,\qquad q_3=\sqrt5-2. \tag{1}
$$

Integrating the decorations gives active-to-inactive weight ratio $W(b)^{m_i}$. The bond signs are independent with means $p,-q$ on even and odd bonds respectively, conditioned on product one. This follows by the two-to-one map from spins to admissible signs. The conditioning disappears on fixed sets in the limit because the product of the omitted means tends to zero. At the target $b=1$ the visible spin law is uniform. Conditional on the spins the decorations are independent with probabilities $(1+h a)/2$ on active bonds and $1/2$ otherwise.

Use a rate-one clock at each bond. Exchange its two visible spins and redraw decorations on that bond and its two neighbours from their target conditional laws given the new spins. Detailed balance follows because the spin exchange is an involution preserving the uniform visible law. In the two transition fluxes the old and new conditional factors just trade places. Outside the three refreshed bonds the factors are unchanged.

For finite-volume irreducibility add a rate-one clock at site zero, resampling its spin uniformly and refreshing both adjacent decoration sets. This is a conditional Gibbs update. Swaps and this reset connect all visible configurations. Decorations have full support on each redraw, so all can be refreshed along swap-and-return operations. The extra clock has no effect on the limiting spatial mean at fixed time. Couple the exchange-only and reset chains with common swap clocks and common random numbers for conditional draws. The number of visible differences is at most the number of resets. Away from the reset, swaps move these differences. Only clocks incident to a difference can create new decoration differences, at total rate bounded by a constant times the number of visible differences (counting all three refreshed bonds per event). Thus the expected number of affected bonds at time $t$ is $O(t+t^2)$, negligible after division by $L$. All energy terms are bounded for fixed $h$.

For the exchange-only model, fixed-time local limits follow by tracing the clocks backwards. Each spin follows a rate-two exchange path. Decorations require the local last refresh, if any, and the spins at that time. Alternatively, the probability of a dependency chain of length at least $n$ is bounded by a constant times $\sum_{k\ge n}(Ct)^k/k!$ by counting time-ordered local events. This permits use of the initial local limit, then averaging over parity. No mixing time bound uniform in $L$ is used.

## 3. Separation walk and exact spectral weight

In the limiting period-two process put $C_r$ equal to the mean of $\mathbb E s_i s_{i+r}$ over starting parities, $r\ge1$. Let $D$ be half the even-minus-odd difference at separation one. Define
$$
 A=(p-q)/2,\qquad v=pq.
$$
At time zero,
$$
 C_{2j+1}=A(-v)^j,\qquad C_{2j+2}=(-v)^{j+1}\quad(j\ge0),\qquad D(0)=(p+q)/2.
$$
Exchanging one endpoint of a nonadjacent pair changes its separation by one. The internal swap of a neighbouring pair leaves its product fixed. Thus
$$
 \dot C_r=2(C_{r-1}+C_{r+1}-2C_r)\quad (r>1),\qquad
 \dot C_1=2(C_2-C_1),\qquad D(t)=D(0)e^{-2t}.
$$
The last equation holds because for either starting parity the two distance-two inputs to the nearest-pair equation sum to the same value.

The reflecting half-line eigenfunctions are $\cos((r-1/2)\theta)$ with rate $2z=4(1-\cos\theta)$, where $z=2(1-\cos\theta)$. Their orthogonality with measure $2\,d\theta/\pi$ on $[0,\pi]$ and substitution in the evolution give
$$
 C_1(t)=\frac2\pi\int_0^\pi e^{-2tz}(1-z/4) F_q(z)\,d\theta,\qquad
 F_q(z)=\frac{(1+v)(A-v)+v(1-A)z}{(1+v)^2-vz(4-z)} . \tag{2}
$$
Indeed the initial cosine transform is the real part of
$(A e^{i\theta/2}-v e^{3i\theta/2})/(1+v e^{2i\theta})$,
which is $\cos(\theta/2) F_q(z)$. Inverting with the multiplier $e^{-2tz}$ gives the initial data and solves the bounded linear equation uniquely on bounded sequences. The denominator is at least $(1-v)^2>0$.

## 4. Entire energy, including the redraw transient

Let $G_b(t)$ be the final equilibrium energy per bond minus the expected energy per bond at time $t$, in the stated limit. Then
$$
 G_b(t)=\frac{m(1)}4\left[C_1(t)+\frac32(p+q)e^{-2t}\right]
       +\frac{m(b)-m(1)}4 (3+2p+q)e^{-3t}. \tag{3}
$$
Conditional on the visible history and clocks, a refreshed active decoration contributes $-m(1)$ in expectation. If no refresh has occurred, neither endpoint has moved and the active contribution is $-m(b)$. No refresh has probability $e^{-3t}$ independently of the initial signs. The mean number of active decorations per bond is $(3+2C_{\rm even}-C_{\rm odd})/4=(3+C_1+3D)/4$ at time $t$, with the two correlations here taken at separation one. It is $3/4$ at the target. This proves (3), including the initial conditional correction. At time zero
$$
 G_b(0)=\big[m(b)(3+2p+q)-3m(1)\big]/4
$$
is strictly increasing for $b>1$. Both discrete contributions in (3) increase strictly with $b$ at every fixed finite time.

The leading amplitude in (2) is
$$
 K(q)=F_q(0)=\sum_{r\ge1} C_r(0)=\frac{A-v}{1+v}
 =\frac{q(1-4q-q^2)}{2(1+3q^2)} .
$$
This gives $K(q_1)=31/1072$, $K(q_2)=1/70$ and $K(q_3)=0$. For $0<q\le q_3$ the density in (2) is positive in the interior. In particular the deficits are positive, with no overshoot of equilibrium. At $q_3$,
$F_{q_3}'(0)=v(1-A)/(1+v)^2>0$.
Since $z=\theta^2+O(\theta^4)$, rescaling $\theta$ by $t^{-1/2}$ in (2) gives
$$
 G_b(t)\sim \frac{m(1)}{4\sqrt{2\pi}}
 \begin{cases}
 K(q)t^{-1/2}, &0<q<q_3,\\
 \tfrac14 F_q'(0)t^{-3/2},&q=q_3 .
 \end{cases} \tag{4}
$$
For either expansion $z\ge4\theta^2/\pi^2$ gives a Gaussian majorant after rescaling (times a quadratic polynomial in the cancellation case). The factor $1/4$ is the ratio of the second to zeroth Gaussian moments for $e^{-2x^2}$. Equivalently the continuum in rate $\lambda=2z$ has a density proportional at its edge to $\lambda^{-1/2}$ or $\lambda^{1/2}$. Detuning the third preparation restores the generic nonzero weight, which changes sign on passing the root.

## 5. Exactly one crossing for each pair

Write $F_i=U_i/V_i$ with numerator and denominator exactly as in (2). For $j>i$ put
$$
 N(z)=U_j V_i-U_i V_j=a_0+a_1z+a_2z^2+a_3z^3 .
$$
For all three comparisons,
$$
 -a_0,\quad -a_2,\quad -a_3,\quad N(1),\quad a_1+8a_2+48a_3
 \quad\text{are each greater than }1/20000. \tag{5}
$$
A reproducible rational certificate is in [check.py](check.py). For a direct recipe use $U_i=(c_i,d_i)$ in increasing powers, $V_i=((1+v_i)^2,-4v_i,v_i)$ with $c_i=(1+v_i)(A_i-v_i)$ and $d_i=v_i(1-A_i)$. Multiply and subtract these coefficient lists, bounding $\sqrt5$ by consecutive multiples of $10^{-16}$ with lower numerator $22360679774997896$. Squaring the endpoints checks this enclosure. Ordinary outward interval operations already suffice for (5).

Thus $N'(z)\ge N'(4)>0$ on $[0,4]$ and $N$ has a single root $z_0\in(0,1)$. The continuum in $G_{b_j}-G_{b_i}$ is negative below rate $2z_0$ and positive above. Both additional atoms are positive by (3), at rates 2 and 3 strictly above $2z_0$. After multiplying the difference by $e^{2z_0t}$, differentiation gives a strictly negative integral plus strictly negative atom derivatives. This rescaled difference starts positive, and (4) makes it eventually negative. Exactly one crossing follows.

This is a criterion and realization for the specified interacting family. The limiting signed response is for one observable. It does not imply faster convergence in a norm on the entire probability distribution.

# A uniform peak-force floor for P1-19

**Result.** Every feasible design of [PC-851, part (b)](https://github.com/OpenRSI-Foundation/physics-commons/issues/178) has a time $0\le t\le 250000/2829$ with $F_w(t)>A=0.01886$. In particular

$$J^*\ \ge\ \frac{0.01886}{2(5/8)^{3/5}}\ >\ \frac{1}{80}.$$

The pointwise strict inequality gives a non-strict infimum bound in the first comparison. The second follows from $(80A)^5>125/16$. This leaves the minimizing design and exact optimum open. All terminating decimals below are rational.

The proof uses the center of mass as a lower estimate of how much compression is needed. Each contact can sustain only a limited integrated force, because the chain starts with fixed momentum and energy. For heavier designs a further constraint comes from how quickly energy can reach the wall.

## 1. Identities and normalizations

Use displacements towards the wall. Body 0 has unit radius, mass and initial velocity. The other 19 bodies start at rest. Every displacement is initially zero. Write $m_j=r_j^3$, $b=0.135$, $b\le r_j\le1$, $\sum_{j=1}^{19}r_j\le7.88$. Let

$$
\delta_i=u_{i-1}-u_i,\quad
\kappa_i=(1/r_{i-1}+1/r_i)^{-1/2}\quad(1\le i\le19),\qquad
\delta_{20}=u_{19},\quad\kappa_{20}=2\sqrt{r_{19}}.
$$

Then $F_i=\kappa_i(\delta_i)_+^{3/2}$, $F_0=0$, $F_w=F_{20}$ and $m_j\dot v_j=F_j-F_{j+1}$. Twice the energy is constant,

$$
\sum_{j=0}^{19}m_jv_j^2+\frac45\sum_{i=1}^{20}\kappa_i(\delta_i)_+^{5/2}=1.
$$

Differentiate to verify this, including at zero overlap. The locally Lipschitz equations continue for all finite times because velocities stay bounded. If the stated termination test ever holds, the free continuation keeps all contacts open or at zero compression.

Write $M=\sum_jm_j$, $P_i=\sum_{j<i}m_j$, $S=\sum_jm_ju_j$, and $Q(t)=\int_0^t F_w$. Then

$$
S'=1-Q,\qquad S=M u_{19}+\sum_{i=1}^{19}P_i\delta_i.
$$

Suppose $F_w\le A$ throughout $[0,T]$, where $s=5/3$ and $T=s/A$. Put $x=At$ and $q(x)=x-x^2/2$. We use these four rows, with overlap allowed at endpoints.

| Row | Lower mass $l$ | Upper mass $U$ | $D$ | $d$ | penalty floor $K$ | cap $B_0$ |
|---|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 5.9 | 0 | 0 | 1 | 283 |
| 2 | 5.9 | 6.3 | 0 | 0 | 38 | 286 |
| 3 | 6.3 | 6.8 | .030 | .029 | 44 | 303 |
| 4 | 6.8 | 7.05 | .043 | .042 | 51 | 311 |

In every row we will have

$$
Q(T)\le s-d,\qquad A S(x/A)\ge g(x):=q(x)+dx-D^2/2,\quad 0\le x\le s. \tag{1}
$$

The first two rows use only $Q(t)\le At$.

## 2. Initial transmission estimate for rows 3 and 4

Sort the bead radii decreasingly for the purpose of bounding mass only. Under decreasing coordinate caps, start each radius at $b$ and fill the remaining length from the largest cap onwards. This maximizes each prefix sum simultaneously, since each prefix is bounded by its cap sum and by the budget minus the minimum remaining length. It therefore maximizes the sum of cubes. For a direct proof, $\sum_j(r_j-z)_+$ is the maximum of the prefix sums minus the prefix length times $z$, including the empty prefix. Integrate against $6z\,dz$ on $[0,1]$.

With all caps 1, the maximizing vector has six units, one .26 and twelve $b$'s, giving $M\le7.0471005$. With four caps 1 and all others .74 the mass including the striker is below 6.3. With five caps 1 and the rest .89 it is below 6.8. Thus in row 3 at least five beads have radii at least .74, and in row 4 at least six have radii at least .89, whatever their order.

For $1\le i\le20$ let

$$
E_i=\sum_{j=i}^{19}m_jv_j^2+\frac45\sum_{k=i}^{20}\kappa_k(\delta_k)_+^{5/2},\qquad W_i=E_i^{2/5},\quad W_0=E_0=1.
$$

The $E_i$ decrease with the spatial index and start at zero for $i>0$. Energy flux gives $\dot E_i=2F_i v_{i-1}$. Bounding the potential at contact $i$ by $E_i$ and the kinetic term at body $i-1$ by $E_{i-1}$ yields

$$
W_i(t)\le(4/5)^{2/5}\frac{\kappa_i^{2/5}}{\sqrt{m_{i-1}}}
\int_0^t W_{i-1}(z)^{5/4}\,dz.
$$

To avoid any differentiation at zero, first differentiate $(E_i+\epsilon)^{2/5}$, bound $E_i^{3/5}/(E_i+\epsilon)^{3/5}$ by 1, integrate and take $\epsilon\downarrow0$. The coefficient is bounded by $.92\, r_{i-1}^{-13/10}$, with an extra factor at most 1.32 for the wall.

Select the striker and respectively five or six qualifying beads in their **physical** order, and use the contact immediately to the right of each selected body. One may skip the others because $W_i$ decreases with index. Use $(n,r,t_0)=(6,.74,1.6)$ or $(7,.89,2.3)$ respectively. Set $a_0=0$, $h_0=1$ and

$$
a_j=1+\tfrac54 a_{j-1},\qquad
h_j=\frac{.92\,t_0}{a_j}\,c_j h_{j-1}^{5/4},
\qquad c_1=1,\quad c_{j>1}=r^{-13/10}.
$$

By induction $W_{20}(t)\le1.32\,h_n(t/t_0)^{a_n}$ on $[0,t_0]$. A selected wall contact could only be the last one. Also $F_w\le 2 W_{20}^{3/2}$ by its potential term. Hence

$$
Q(t_0)\le\frac{2(1.32\,h_n)^{3/2}t_0}{1+3a_n/2}<.001.
$$

The two outward upper bounds are .0001972 and .0001232. Since $At_0\ge D$, we have $Q(x/A)\le .001+(x-D)_+$ for all $0\le x\le s$. Integrating $1-Q$ and using $(x-D)_+^2\le(x-D)^2$ proves (1) with $d=D-.001$.

## 3. Compression from a bounded impulse

Let $I_i=\int_0^T F_i(t)\,dt$. The suffix momentum at $T$ equals $I_i-Q(T)$, while the total momentum is $1-Q(T)$. Subtract $\lambda$ times the total from the suffix, with $0\le\lambda\le1$. Cauchy–Schwarz and the kinetic energy bound give

$$
I_i\le (1-\lambda)(s-d)+\lambda+
\sqrt{\lambda^2P_i+(1-\lambda)^2(U-P_i)}.
$$

For any $y>0$ bound the square root of $z$ by $(z+y^2)/(2y)$. Denote the resulting affine expression by $u+vP_i$. Choose $H_i$ with

$$
P_i(I_i/s)^{2/3}\le H_i.
$$

Here is the entire certificate for these choices. Each triple represents $100(\lambda,y,H_i)$. The final triple in each row applies to all $7\le i\le19$.

~~~text
1   94 94 113   80 120 251   63 126 394   46 118 531   25  90 639   13 62 664   13 62 664
2   94 96 113   81 122 251   66 130 396   50 126 537   32 106 657   14 64 714   14 64 714
3   94 96 113   82 122 251   68 134 397   54 132 541   38 118 670   20 86 761   14 68 770
4   94 96 113   83 124 251   69 134 398   55 136 543   40 124 676   24 98 776   14 70 799
~~~

Indeed, $0\le P_i\le\min(i,U)$ and $u+vP_i>0$. Check $z^3(u+vz)^2\le s^2H_i^3$ at the right endpoint of that interval, or at $-3u/(5v)$ if $v<0$ and this point precedes the endpoint. Differentiation gives exactly this maximum.

## 4. Sum and contradiction

Let brackets denote the average on $0\le x\le s$ and set $\phi=q+1/4>0$. Since gaps only reduce $S$, bound each overlap by its positive part. Hölder's inequality gives $\langle\phi F_i(x/A)^{2/3}\rangle\le\langle\phi^3\rangle^{1/3}(A I_i/s)^{2/3}$. Applying (1) and using the wall cap directly,

$$
\langle\phi g\rangle\le A^{5/3}\langle\phi^3\rangle^{1/3} B,\qquad
B=M(4r_{19})^{-1/3}+\sum_{i=1}^{19}H_i(1/r_{i-1}+1/r_i)^{1/3}.
$$

Put $z_j=(m_j-b^3)/(1-b^3)$, so $z_0=1$. We have

$$
(1/r_{i-1}+1/r_i)^{1/3}\le2.457-.42(z_{i-1}+z_i).
$$

Indeed the left side is convex in either mass separately with the other fixed. For $f(m)=(m^{-1/3}+a)^{1/3}$ its second derivative is $(10+12a m^{1/3})m^{-8/3}(m^{-1/3}+a)^{-5/3}/81$. Interpolate the four corner bounds successively in the two coordinates. Also $(4r_{19})^{-1/3}\le1.229$.

The deduction $\sum_i H_i(z_{i-1}+z_i)$ is at least $K$ from the table. Start with $H_1$ from the striker. The other coefficients are $H_j+H_{j+1}$ for $1\le j<19$ and $H_{19}$ for the last bead. Fill the smallest coefficients first up to capacity 1 each until reaching $\max(0,(l-1-19b^3)/(1-b^3))$, a lower bound on $\sum_{j=1}^{19}z_j$. This minimizes the relaxed linear sum by exchange.

Thus $B\le1.229 U+2.457\sum_i H_i-.42K<B_0$. Yet in all four rows

$$
\langle\phi g\rangle^3>A^5\langle\phi^3\rangle B_0^3 .
$$

This contradicts the preceding inequality. All moments use just $\langle x^k\rangle=s^k/(k+1)$. The accompanying [exact check](verify.py) verifies the scalar inequalities with rational arithmetic and upper radicals rounded by integer comparisons. No choice of radii is sampled.

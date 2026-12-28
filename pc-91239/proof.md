# The saving in the layered tidal impulse problem tends to zero

Denis Titov (DTitovAI) · PC-91239

**Theorem.** In the [stated finite pencil](https://github.com/OpenRSI-Foundation/physics-commons/issues/11046), with the cap on entire eigenspaces and no separation assumption,
$$
                         A_n=S_n+o(1).
$$
In particular the answer is **yes**. The result is about an infimum. It allows a strict saving at each fixed $n\ge3$.

## 1. Inputs and strategy

Write $A=\rho_1$, $a=5/2$, $c=4/5$, $\gamma=6/5$, $d_0=c/\gamma=2/3$, $q=d_0/5$. Depth $v_i=-\log r_i$ increases inward. Write $\nu=\sum d_i\delta_{v_i}$ and $E(v,w)=\exp(-a|v-w|)$. Use the $M,K,f,b_i,d_i,w_\lambda$ of the question. The positive matrix $M^{-1/2}KM^{-1/2}$ and its realizations with extra zero modes are denoted by $T$.

We use the upper construction and coercive estimates of X. Zhang and Z. Cui, [Sharing a tidal impulse, fixed version](https://github.com/DelicateNorman/layered-tidal-impulse/blob/f358b2c43eeb78ba8f07637ed99b79cd71bc9f76/proof.md), abbreviated ZC. We give the details needed for the transfer in §8 below. In particular $A_n\le S_n$ and
$$
 S_n=d_0 n+q\log n+C_*+o(1).
$$
Take any feasible sequence with $A\le S_n+O(1)$, $n\to\infty$. The following consequences of ZC apply with constants uniform along it.

* $A=S_n+O(1)$, the mass of every unit depth interval is bounded by a constant $C$, and $H_0=\sum_{i<m}d_i r_i^3=O(1/n)$.
* With $B(v,w)=\int e^{-5\operatorname{dist}(u,[v,w])}\,d\nu(u)$ (unordered endpoints),
$$
 \int (B(v,v)-d_0)^2\,d\nu(v)
 +\iint E(v,w)^2(B(v,w)-d_0)^2\,d\nu(v)d\nu(w)\le C. \tag{1}
$$

The new step is to count **exact resonances in limits of finite amounts of density**, while retaining a vanishing error for the trace farther in. We need a localized spectral estimate for this split. A bound with an unspecified additive constant for each part would lose the conclusion.

## 2. A shrinking spectral window

Let $p_i=r_i^{5/2}$, $D=\operatorname{diag}(d_i)$. We have $Mp=f/2$ and
$$
 ((K-cM)p)_i=d_i p_i L_i,\qquad L_i=\tfrac25(\rho_i-1)+\sum_{j<i}d_j(a_{ij}^3-\tfrac35 a_{ij}^5)\ge0.
$$
The weights are the spectral measure at the normalized mass vector $M^{1/2}p/\|M^{1/2}p\|$. Its mean is at least $c$. Since $M\ge D/2$ and $p^TMp\ge1/2$,
$$
 \sum w_\lambda(\lambda-c)^2
 \le 4\sum_i d_i e^{-5v_i}L_i^2
 \le C' H_0^{5/3}.
$$
To check the final inequality assume $0<H_0<1$ and put $v_*=\frac13\log(1/H_0)$. Above the split ($v_i\le v_*$), $L_i\le H_0 e^{3v_i}$ because every exterior nonsurface jump enters $H_0 e^{3v_i}$ with coefficient at least one, including the current jump if internal. For $v_i>v_*$, the mass at depths in $(0,v_*]$ is at most one, the mass in $(v_*,v_i]$ is at most $C(1+v_i-v_*)$, and the inner exponential sum is bounded by the unit interval estimate. Thus $L_i\le C(1+v_i-v_*)$ there. Summing in unit intervals costs at most $C H_0^2 e^{v_*}+C e^{-5v_*}$ by geometric summability even with the quadratic factor. This is $O(H_0^{5/3})$. Zero excess is immediate. For $\epsilon_n=n^{-1/6}$ let $P_n$ project on $|\lambda-c|\le\epsilon_n$. The mass outside is $O(n^{-5/3}\epsilon_n^{-2})$, and its absolute first moment about $c$ is $O(n^{-5/3}/\epsilon_n)$. Thus
$$
                    \operatorname{tr}(TP_n)\ge nc-o(1). \tag{2}
$$
Here a single share at a repeated eigenvalue needs only one copy in the trace.

## 3. A trace estimate with a small error at large depth in density

Use the outside-in density coordinate $x\in(0,A)$, with the layer of jump $d_i$ occupying $(\rho_{i+1},\rho_i)$, and set $v(x)=v_i$. Write $U_{ij}^{\rm phys}=(M^{-1})_{ij}$. For an interval of whole jumps $J=(H,A)$ define
$$
 L(J)=\sum_{i\in J}d_i b_i U^{\rm phys}_{ii}
       -\tfrac35\sum_{i\in J,j}d_i d_j E(v_i,v_j) U^{\rm phys}_{ij}.
$$
Use both indices on the whole planet unless marked. For $1\le H<A$ we claim
$$
 L(J)\le\gamma\left[A-H-q\log(A/H)\right]+O(H^{-1/6}). \tag{3}
$$
For $H=0$ the corresponding upper bound is $\gamma[A-q\log A]+O(1)$. In particular $\operatorname{tr}T-nc\le C$. We will use (3) only at cuts between groups.

Here is the derivation, keeping the tails in ZC §§15–22. The estimates recalled in §8 give, writing $E_{ij}=E(v_i,v_j)$,
$$
 \rho_i U^{\rm phys}_{ii}=\gamma+\frac{\gamma^2}{\rho_i}
 \left(\tfrac13\sum_{j\ge i}d_j E_{ij}^2-\tfrac12\sum_{j<i}d_j E_{ij}^2\right)+O(\rho_i^{-2}),
\quad
 \sqrt{\rho_i\rho_j}U^{\rm phys}_{ij}=\gamma E_{ij}+O(\rho_i^{-1}+\rho_j^{-1}).
$$
Unit masses are bounded, so $|\rho_i-\rho_j|\le C(1+|v_i-v_j|)$ and ratios are bounded by the same expression up to constants. Errors summed over $i\in J$, including exchanging denominators in exponential pair terms, cost $O(\sum_{i\in J}d_i/\rho_i^2)=O(1/H)$. Pairs straddling the cut have total exponentially weighted mass $O(1)$ by summing unit bins on either side, so contribute $O(1/H)$ to these corrections. For each internal pair $j<i$ the first-order coefficient after division by $\gamma$ is $a_{ij}^3-7a_{ij}^5/5$ in units $d_i d_j/\rho_i$. Thus
$$
 L(J)/\gamma=A-H-\tfrac15\sum_{i\in J} d_i B(v_i,v_i)/\rho_i+
 \sum_{j<i\text{ in }J}d_i d_j(a_{ij}^3-a_{ij}^5)/\rho_i+O(1/H).
$$
The single sum uses (1) at cost $O(H^{-1/2})$ to replace $B$ by $d_0$. The right sum $\sum_{i\in J} d_i/\rho_i$ differs from $\log(A/H)$ by $O(1/H)$ by bounded mesh.

For clarity, here is the pair estimate. In two unit bins $I,J'$ of the restricted measure of masses $U,V$, ordered by increasing depth with offset $k\ge0$, put $F(x)=\nu_J(I\cap(-\infty,x])$, $G(y)=\nu_J(J'\cap[y,\infty))$, where $\nu_J$ retains precisely the jumps in $J$. For $z\le x<y$, $z,x\in I,y\in J'$, $s=y-x$,
$$
 B(z,y)-B(z,x)\ge e^{-5}(1-e^{-5s})G(y).
$$
Square, weight by $e^{-5s}$ and integrate the triple against $\nu_J$. Bounding the squared difference through $d_0$ and integrating out one endpoint gives
$$
 \int_{x<y}F(x)G(y)^2 e^{-5s}(1-e^{-5s})^2\,d\nu_J(x)d\nu_J(y)
 \le C(U+V)D_I,
$$
where $D_I$ is the double integral in (1) restricted to first variable in $I$. Indeed $x-z\le1$ permits replacing $e^{-5s}$ by $e^5 E(z,y)^2$ or $e^5 E(z,x)^2$. Hölder with exponents $6,6/5$, using $1-e^{-2s}\le(1-e^{-5s})^{1/3}$, bounds the unweighted-denominator pair sum in these bins by
$$
 C e^{-13k/6}D_I^{1/6}U^{2/3}V^{1/2}.
$$
Here $\int F^{-1/5}d\nu_J\le(5/4)U^{4/5}$ and $\int G^{-2/5}d\nu_J\le(5/3)V^{3/5}$ on their bins, including end atoms. Replace the last two powers by $C(U+V)^{5/6}$. Densities in the two bins differ by a factor at most $C(1+k)$. Apply Hölder again over $I$ at fixed $k$ and use $\sum_{i\in J}d_i/\rho_i^{6/5}\le5H^{-1/5}$. This gives $O(H^{-1/6})$ after summing $k$, proving (3). The surface adds a bounded term for the whole trace.

## 4. Limits in the density coordinate

We specify the operators and convergence in detail. In formulas on $(0,A)$ set $l(x)=1+x$ and
$$
 b(x)=x+\int_x^A e^{-3(v(y)-v(x))}\,dy,\qquad
 R(x)=\mathbf1_{x>1}/l(x).
$$
The first formula equals $b_i$ even inside a jump. On $L^2(0,A)$ define
$$
 Q=\operatorname{mult}(b/l)-\tfrac35\,\frac{E(v(x),v(y))}{\sqrt{l(x)l(y)}} ,
$$
where two-variable terms denote integral kernels. Then $c_1 I\le Q\le C I$ for some $c_1>0$. For the lower bound the gravity kernel before normalization sends $p_i$ to at most $b_i p_i$, so weighted Cauchy–Schwarz bounds its quadratic form by multiplication by $b$. Use $b\ge\max(1,x)$. The upper bound follows from bounded bin mass and exponential summability.

Temporarily use the base norm
$$
 M_0[X]=\tfrac12 X(0)^2+\tfrac16\int_0^\infty \rho(u)(X'(u)+a X(u))^2\,du,\qquad
 \rho(u)=|\{x:v(x)\le u\}|.
$$
Here $|\cdot|$ denotes Lebesgue measure. Minimizing between nodes recovers the gradient terms of $M$ since the squared norm of exponential propagation over length $D$ is $(1-e^{-5D})/5$. Add $\tfrac12\int_1^A X(v(x))^2dx$ to obtain the actual mass. The base evaluation map $W:X\mapsto\sqrt l\,X(v(x))$ has Gram operator $G=WW^*$ with kernel
$$
 \sqrt{l(x)l(y)}\,E(v(x),v(y))\,g(\tau),\quad \tau=\min(v(x),v(y)),
$$
$$
 g(t)=2e^{-5t}+6\int_0^t\frac{e^{-5(t-u)}}{\rho(u)}du
 =(2-\gamma)e^{-5t}+\gamma/A+
 \gamma\int_1^A z^{-2}e^{-5(t-v(z))_+}\,dz .
$$
The identity follows by integrating $1/\rho(u)=1/A+\int_1^A z^{-2}\mathbf1_{v(z)>u}dz$. The actual evaluation Gram and stiffness realization are
$$
 U=G-\tfrac12 G R^{1/2}(I+R^{1/2}G R^{1/2}/2)^{-1}R^{1/2}G,\qquad
 T=Q^{1/2}UQ^{1/2}. \tag{4}
$$
Indeed $U=W(I+W^*RW/2)^{-1}W^*$, so its kernel is $\sqrt{l(x)l(y)}U^{\rm phys}_{ij}$ on the corresponding jumps. Thus nonzero spectral data agree with the pencil, and $L(J)=\operatorname{tr}(\mathbf1_J UQ)$.

At $t=v(x)$, $g(t)$ lies between positive constant multiples of $1/l(x)$. For the upper estimate use $\rho(t)/\rho(u)\le C(1+t-u)$ for $0\le u\le t$ and the unit mass bound, and for the lower estimate use monotonicity. Since $|x-y|\le C(1+|v(x)-v(y)|)$, both $G$ and the integral part of $Q$ have kernels bounded by $C e^{-\delta |x-y|}$ for fixed $\delta>0$. In particular $G$ is uniformly bounded, $U\ge c_2 G$ for $c_2>0$, and the diagonal of $G$ is bounded below. Extend $G,U,T$ by zero and $Q$ by the identity to $L^2(0,\infty)$.

Pass to one subsequence for which the ordered depth differences converge in $[0,\infty]$ for almost every pair, and depths converge for almost every $x$. To see this, extract on rational pairs, then use monotonicity of the exponential of the difference in each variable on ordered rectangles. The upper and lower rational envelopes agree almost everywhere by integration of their shifted bounds. Equivalently, form groups by taking all points at bounded distance from a fixed positive rational coordinate, using one-variable monotone subsequences for distances to each rational as well. These sets are intervals up to null sets, and overlapping ones coincide up to endpoints. Two distinct points at bounded limiting distance have an intervening rational to which both distances are bounded. Within each positive-length group the depth after centering at its rational converges almost everywhere to a finite nondecreasing function $w$. All other coordinates have no finite-distance partners almost everywhere. The outer group is exactly $(0,1)$ up to null sets by $H_0\to0$.

Write $\chi_H$ for multiplication by $\mathbf1_{(0,H)}$. Formulas for $b,g$ and dominated convergence give pointwise almost everywhere limits of the kernels and the multiplication coefficients. For $b$ the tail is exponentially bounded in density distance, and for $g$ use the integrable weight $z^{-2}$. Consequently $G_n,Q_n$ converge strongly, with $G_n\chi_H$ converging in Hilbert–Schmidt norm for fixed $H$. Here and below subscripts label planets. The limiting kernels have no connections between groups and vanish on the ungrouped part. The multiplier in $Q$ remains. For an inner group $(s,s+h)$, $s\ge1$, the limit is exactly the same model on the entire depth line with
$$
 \mu=w_\#(dx|_{(s,s+h)}),\quad
 \rho(t)=s+\mu((-\infty,t]),\quad
 b(t)=\rho(t)+\int_{u>t}e^{-3(u-t)}d\mu(u).
$$
Indeed the diagonal base kernel there is $6\int_{-\infty}^t e^{-5(t-u)}/\rho(u)\,du$ by the formula for $g$ (the part $z\ge s+h$ contributes $\gamma/(s+h)$, interpreted as zero for infinite $h$). This is obtained with $X(t)=\int_{-\infty}^t e^{-a(t-u)}(X'+aX)(u)du$. The limiting mass has the gradient integral on the line and the full $\frac12\int X^2d\mu$ term. The outer group is the single surface jump, with eigenvalue $c$ of multiplicity one. The unit interval bound passes to $\mu$ with at most a constant enlargement.

We detail two local convergence facts about (4). Bounded strong convergence passes to the continuous functions of self-adjoint operators used here by uniform polynomial approximation. Hence $U_n,T_n$ converge strongly and $U_n\chi_H$ converges in Hilbert–Schmidt norm by (4). Also $[\chi_H,Q_n]$ converges in Hilbert–Schmidt norm, uniformly bounded in that norm independently of $H$ by exponential kernel decay across a cut. The same is true for $[\chi_H,Q_n^{1/2}]$. In fact if $B=Q_n^{1/2}$, the latter commutator equals
$$
 \int_0^\infty e^{-tB}[\chi_H,Q_n] e^{-tB}\,dt
$$
by the product rule and $B\ge\sqrt{c_1}I$. Moving $\chi_H$ through $Q_n^{1/2}$ now proves
$$
             T_n\chi_H\longrightarrow T_\infty\chi_H
              \quad\text{in Hilbert–Schmidt norm}. \tag{5}
$$
The multiplication of a convergent Hilbert–Schmidt factor by uniformly bounded strongly convergent factors here uses strong convergence of their adjoints on the right, which holds for all the displayed products.

Let $P=\mathbf1_{\{c\}}(T_\infty)$. We obtain
$$
 \limsup_n\operatorname{tr}(\chi_H T_n P_n)\le c\operatorname{tr}(\chi_H P\chi_H). \tag{6}
$$
Indeed on the window one can bound $\lambda$ by $\lambda^2/(c-\epsilon_n)$. Majorize its indicator by a fixed continuous cutoff equal to one near $c$ and between zero and one. Apply (5) on both sides of the cutoff, then shrink its support to $\{c\}$ by dominated convergence. This argument also discards ungrouped mass even if it carries trace at eigenvalues tending to zero.

## 5. Multiplicity, infinite groups and separated cuts

In any inner group, finite or infinite, the dimension of the eigenspace at $c$ is at most two. A nonzero eigenvalue in (4) has the same multiplicity in the displacement problem by transferring between $B^*B$ and $BB^*$ with $B=Q^{1/2}W(I+W^*RW/2)^{-1/2}$. For such a displacement put
$$
 \phi(t)=\int e^{-a|t-u|}X(u)\,d\mu(u),\quad
 p=\tfrac c6\rho(X'+aX),\qquad z=\phi'.
$$
We have $X\in H^1(\mathbb R)$ from the convolution realization and $\rho\ge1$. The function $\phi$ is in $H^1$ too, since $\int X^2d\mu<\infty$ and the mass per unit interval is bounded (sum the exponentially decaying kernels and their first derivatives bin by bin). The weak equation is the linear measure system
$$
 X'=6p/(c\rho)-aX,\qquad \phi'=z,\quad
 dp=a p\,dt+\big[-(b-c/2)X+\tfrac35\phi\big]d\mu,\qquad
 dz=a^2\phi\,dt-2aX\,d\mu .
$$
Use right limits for $p,z$ and continuous $X,\phi$. Initial data at a nonatom determine the solution on every compact interval. For example, apply contraction on intervals where length plus mass times a bound on the coefficients is small, treating finitely many large atoms by their explicit invertible jumps. The skew form on two solutions
$$
 X_1p_2-p_1X_2-\frac{3}{10a}(\phi_1 z_2-z_1\phi_2)
$$
is constant by these equations, including jumps. It vanishes along a sequence going to $-\infty$ since $\rho$ is bounded on any left half-line and all four entries are square integrable there. Thus the initial data lie in an isotropic subspace of a nondegenerate skew form in dimension four, proving the bound.

For fixed $H$ the local trace of $T_n$ is at least $c_3 H-C$ for large $n$. In detail,
$$
 \|U_n^{1/2}Q_n^{1/2}\chi_H\|_{\rm HS}
 \ge \|U_n^{1/2}\chi_H Q_n^{1/2}\|_{\rm HS}-C
 \ge \sqrt{c_1c_2\operatorname{tr}(\chi_H G_n\chi_H)}-C
 \ge c_4\sqrt H-C .
$$
The squared first norm is the local trace. By (2) and (3) the positive operator $T_n(I-P_n)$ has bounded total trace. An infinite group starting at finite $s$ would bound the right side of (6) uniformly for all $H>s$, since on that group the rank is at most two and the preceding interval has finite local resonant trace by (5). This contradicts the local lower bound as $H$ increases. Thus there are arbitrarily large finite $H$ cutting no positive-length group in its interior.

For such a fixed cut, it is possible to take a whole-jump cut $H_n=H+o(1)$. Otherwise some interval of fixed length straddling $H$ on both sides would have depth difference zero along a subsequence. All cross-cut kernels of $G_n$ and the integral part of $Q_n$ tend to zero in Hilbert–Schmidt norm by domination. This holds also for $H_n$ since a strip of vanishing width costs $o(1)$ in squared norm. Hence $[\chi_{H_n},Q_n^{1/2}]$ and $[\chi_{H_n},U_n]$ tend to zero in that norm by the integral identity and (4), using the commutator identity for an inverse. In (6) one may likewise use $H_n$ by first increasing $H$ by any fixed positive amount and then decreasing to $H$.

For the complementary projection $J_n=I-\chi_{H_n}$,
$$
 \operatorname{tr}(J_n T_n)=\operatorname{tr}(J_n U_n Q_n)+o(1).
$$
Indeed, with $B=Q_n^{1/2}$ the difference is $\operatorname{tr}([B,J_n] B U_n)$, a product of off-diagonal blocks across the cut after taking the trace. Both off-diagonal factors have vanishing Hilbert–Schmidt norm by the commutator bounds. This justifies using (3) for the complementary trace without an additive constant. All these trace comparisons take place on the finite planets.

## 6. The cost of a resonant group

Consider a finite inner group of mass $h$ starting at $s$. Put $Y(t)=\sqrt{\rho(t)/6}(X'+aX)(t)$, so the base norm is $\|Y\|_2^2$. Move $c\int X^2d\mu/2$ to the stiffness side. On this base space define the operator $D_*$ of the form
$$
 \int(b-c/2) X^2 d\mu-\tfrac35\iint X(t)X(u)E(t,u)\,d\mu(t)d\mu(u).
$$
It is positive by the weighted bound of §4 and $b\ge1$, and trace class by the square-integrable evaluation map for finite $\mu$. Its eigenspace at $c$ has exactly the required dimension $k$ by the weak equation.

The kernel in $Y$ coordinates is particularly useful. For $u\le v$, outside a null set of endpoints, it is
$$
 \frac{6e^{-a(v-u)}}{\sqrt{\rho(u)\rho(v)}}
 \int_{t\ge v} e^{-5(t-v)}
 \left[b(t)-\tfrac25-\tfrac35
 \left(\rho(t)-\rho(u)+\int_{w>t}e^{-5(w-t)}d\mu(w)\right)\right]d\mu(t). \tag{7}
$$
Indeed the two impulse responses supported above $u,v$ overlap at $t\ge v$ in the local part. In the gravity part the second variable from $u$ to $t$ contributes its full mass, and beyond $t$ it acquires the factor $e^{-5(w-t)}$. At atoms of $t$ the full atom is counted just once. The bracket equals
$$
 \tfrac25(\rho(t)-1)+\tfrac35\rho(u)
 +\int_{w>t}(e^{-3(w-t)}-\tfrac35e^{-5(w-t)})d\mu(w).
$$
The integrand lies between zero and $2/5$ by differentiation. Thus the bracket is positive and at most $\frac25(s+h-1)+\frac35\rho(u)$. The kernel is strictly positive on the square below the essential upper end of $\mu$ and zero outside it. Its largest eigenvalue is simple. Indeed taking absolute values strictly improves a sign-changing real maximizer, and any nonnegative maximizing eigenfunction is positive almost everywhere on this support. Two orthogonal top eigenfunctions are impossible.

Integrate (7) on the diagonal, justified directly by factoring the operator through the Hilbert–Schmidt evaluation map and applying Fubini to each of the two forms. As $\rho\ge s$,
$$
             \operatorname{tr}D_*\le \gamma h\left(1+\frac{2(h-1)}{5s}\right). \tag{8}
$$
If $k=1$, (8) forces $h\ge d(s)$ by the defining equation and monotonicity in $h$. If $k=2$, there must also be an eigenvalue greater than $c$. Thus the trace exceeds $3c$ and $h>3/2$ since $(3/2)(1+1/5)<3d_0$. Meanwhile $d(s)<3/4$ at all $s\ge1$, by substitution. This pays for two successive steps. Higher multiplicities were excluded in §5.

## 7. Closing the estimate

Set $F(s)=s+d(s)$. It is increasing, since $d'(s)=-(d(s)-d_0)/(s+(4d(s)-2)/5)>-1$. At an allowed cut $H>1$, let $k(H)$ be the total multiplicity at $c$ before the cut, including one for the surface. It is finite by (5). By §6 and monotonicity of $F$, accumulating the resonant groups in order, with any extra mass only increasing the available density, gives
$$
                       H\ge S_{k(H)}.
$$
Combine (2), (6) and (3) for the tail, using $0\le T_nP_n\le T_n$. For fixed such $H$,
$$
 d_0 n\le d_0 k(H)+A-H-q\log(A/H)+O(H^{-1/6})+o_n(1)
$$
in the upper-limit sense. Thus $k(H)\to\infty$ as the cuts increase, since $A=S_n+O(1)$ implies $H-d_0 k(H)\le q\log H+O(1)$. As $A/n\to d_0$,
$$
 \liminf_n(A-S_n)\ge H-d_0 k(H)-q\log H+q\log d_0-C_*-O(H^{-1/6}).
$$
The function $H-q\log H$ is increasing here. Substitution of $S_{k(H)}$ gives a right side tending to zero. Apply the subsequence argument to planets within $1/n$ of the infimum along a subsequence attaining the lower limit. Together with the upper construction this proves the theorem.

## 8. Verification of the background estimates used here

This section records the ZC inputs and their derivation to make clear the scope of reuse. The equal-share construction, exceptional-bin argument, evaluation comparison and ordered-pair estimate are due to ZC §§5–7 and 11–24. We need the bounds on near minimizers, not a presumption of convergence of their profiles.

**Upper endpoint.** In vanishing successive ratios the squared frequency of a jump $d$ above exterior density $s$ is $d(s+2d/5)/(d/2+5s/6)$. Tuning to $c$ gives the stated recurrence. Its expansion $d(s)=d_0+4/(45s)+O(s^{-2})$ first gives $S_n=d_0 n+O(\log(2n))$ and then the summable error $O(\log(2n)/n^2)$ in the differences after subtracting $d_0 n+q\log n$.

For fixed $n=m>1$ write tuned jumps $d_i^0$, exterior densities $s_i$ and $m_i=d_i^0/2+5s_i/6$. Set $t_i=\eta^5 z_i,\ d_i=d_i^0+\eta^5 y_i$ for $i<n$, $z_i>0$. The whitened pencil after subtracting $cI$ and dividing by $\eta^5$ extends smoothly to zero in $\eta$ since cubic radius ratios contribute powers of $\eta^6$. Its limit is Jacobi, with last diagonal zero, other diagonals
$$
 [(s_i+4d_i^0/5-2/5)y_i+(d_i^0-2/3)\sum_{i<j<n}y_j]/m_i
$$
and neighboring entries $(2s_i/3-3d_i^0 d_{i+1}^0/5)z_i/\sqrt{m_i m_{i+1}}$. The normalized impulse tends to the last coordinate. These controls invert triangularly. A Jacobi matrix with positive neighboring entries and last diagonal zero is smoothly parametrized by its simple eigenvalue spacings and all but one positive endpoint weights locally. Indeed the shift is fixed by weighted mean zero, and orthonormalizing successive monomials with positive leading coefficient on those weighted nodes reconstructs the matrix starting at the last coordinate. The inverse is smooth by simple spectral projections. Start with distinct equally weighted nodes of mean zero. The implicit function theorem preserves spacings and equal weights for positive small $\eta$, proving the upper bound.

**Coercivity.** Put $g_c(\lambda)=(2c-c^2/\lambda)_+$ for positive arguments, zero at zero. The weighted bound of §4 gives $K\ge(2/5)\operatorname{diag}(d_i b_i)$. Also $K^{-1}$ is entrywise nonnegative since taking absolute values lowers the quadratic objective for nonnegative data. By §2, $Kp\ge (2/5)f$, so
$$
 \sum w_\lambda/\lambda\le 1/c,\qquad
 \operatorname{tr}g_c(T)\ge n[c+c^2\Delta],\quad
 \Delta=1/c-\sum w_\lambda/\lambda\ge0.
$$

Use unit depth bins of masses $D_j$ and $Z_j=\sum e^{-|j-k|/2}D_k$. A bin is heavy above $10^5$ and exceptional when the contribution to $Z_j$ from heavy bins exceeds $10^5$. Denote total exceptional mass by $h_e$ and the other sites by $R_0$. By geometric summation there are at most $5h_e/10^5$ exceptional bins and their $Z_j$ sum to at most $30h_e$ (the contribution of nonheavy bins is at most $5\cdot10^5$ per bin). At other bins $Z_j\le6\cdot10^5$. Constants below are absolute until near optimality is imposed.

Use the full mass Hilbert space before interpolation and let $k_i$ represent evaluation. Its squared norm is at most $2/\rho_i$ by restricting to the inner ball. Indeed with $u=\log r$ the mass is $\int_{-\infty}^0 \rho|JX|^2du$ with $JX=(X,(X'+X/2)/\sqrt6)$, equivalent by integration by parts to the norm in §4 including all the mass terms. In this orientation the cross term gives a nonnegative jump sum, so $\int\rho |X'|^2\le6M[X]$. Let $T_R$ retain both stiffness indices in $R_0$, using the full $b_i$ and the same evaluation vectors. Then
$$
 \operatorname{tr}g_c(T)\le\operatorname{tr}g_c(T_R)+0.4h_e+C.
$$
To check this, the cross gravity terms cost $O(\sqrt{1+h_e})$ in trace norm by the evaluation bound, bounded regular bin totals and $\sum_{\rm exc}d_i/\sqrt{\rho_i}\le C\sqrt{1+h_e}$ by cumulative mass. Drop the negative semidefinite exceptional gravity block for an upper estimate. On exceptional bin $j$ put $W_j=\sum_{i\in j}d_i/\rho_i$. Impose zeros at the deeper endpoints of $N_j=\lceil100+\sqrt{Z_jW_j}\rceil$ equal subintervals. Then squared evaluations are at most $6/(N_j\rho_i)$ on unit vectors. Using $b_i-\rho_i\le 2Z_j$, the compressed positive exceptional trace costs at most $.06h_e+12\sum\sqrt{Z_jW_j}$. Codimension costs at most $2c\sum N_j$ by interlacing, and $g_c$ is increasing and four-Lipschitz for the trace norm comparison. Since $\sum W_j\le1+\log(1+h_e)$ by cumulative mass, the stated bound follows.

**Evaluation comparison.** Embed the space isometrically by $\sqrt\rho JX$, zero in vacuum. Compare $v_i^*=\sqrt{\rho_i} k_i$ in this embedding with $l_i^*=J\phi_i$ on the line, $\phi_i=\gamma e^{-a|u-u_i|}$, $u_i=\log r_i$. Here stars are labels. The latter represent evaluation on the line by integration by parts, with Gram $\gamma E_{ij}$. Extend test functions in vacuum by $X(0)e^{-au}$ and use density one there only for estimating their norm, which stays bounded by a constant times the original. Write $\rho_e$ for that extension of the density. For $e_i=\rho_i k_i-\phi_i$ in the original space, with $\phi_i$ restricted to the fluid,
$$
 \langle e_i,X\rangle=\int_{\mathbb R}(\rho_i-\rho)l_i^*\cdot JX\,du,\qquad
 \|e_i\|^2\le C\int(\rho_i-\rho)^2 |l_i^*|^2/\rho_e\,du\le C/\rho_i.
$$
Indeed $|\rho_i-\rho|\le C e^{|u-u_i|/2}$ by the regular bin definition and $\rho_e^{-1}\le C e^{|u-u_i|/2}/\rho_i$. Hence $\|v_i^*-l_i^*\|\le C/\rho_i$ by also estimating the square root density difference. Expanding $\|e_i\|^2$ yields the diagonal formula in §3 because the left and right integrals of $|l_i^*|^2$ are $\gamma^2/2,\gamma^2/3$ with exponential tails of rate five. These estimates apply to every site once all bin totals are bounded, with possibly enlarged constants.

**Misplaced frequencies.** Let $V,L$ have regular columns $\sqrt{d_i}v_i^*,\sqrt{d_i}l_i^*$ respectively. Then $\|L\|+\|V\|\le C$ by the weighted row bound and $\|V-L\|_{\rm HS}\le C$ since $\sum d_i/\rho_i^2\le2$. The operator $T_R$ dominates $(2/5)VV^*$ and differs from $LL^*$ by bounded Hilbert–Schmidt norm. Indeed the diagonal correction has squared column cost $O(\sum_{R_0}d_i/\rho_i^2)$ and the gravity matrix squared cost is bounded by $C\sum_{i,j\in R_0}d_i d_j E_{ij}^2/(\rho_i\rho_j)\le C$ by symmetry and bounded regular totals. On the bounded spectrum of $T_R$, $x-g_c(x)\ge c_5 x(x-c)^2$ for some $c_5>0$. Thus
$$
 \operatorname{tr}g_c(T_R)\le\operatorname{tr}T_R-c_6\mathcal E+C,\qquad
 \mathcal E=\|(LL^*-cI)L\|_{\rm HS}^2 .
$$
This follows by first bounding $\|(T_R-cI)V\|_{\rm HS}^2$ and then using the comparisons above. Pairing $(LL^*-cI)l_i^*$ with $l_j^*$ gives $\gamma^2 E_{ij}(B_R(v_i,v_j)-d_0)$ with the inner integral restricted to regular sites. Thus both terms in (1) restricted throughout to regular sites are $O(\mathcal E)$, by individual testing and by applying $L^*$.

Expand the regular trace as in §3, now with no cut. First-order corrections involving exceptional partners cost at most $C\sum_{\rm exc}d_i/\rho_i\le C(1+\log(1+h_e))$ by summing regular partners and $\rho_i/\rho_j\le C e^{|v_i-v_j|/2}$ when $j$ is regular. All quadratic remainders cost $O(1)$ by the regular estimates. For regular pairs use the same proof as §3 with density ratio $C e^{(k+1)/2}$, absorbed by the geometric factor. The pair cost is $O(\mathcal E^{1/6})$ and the single-sum replacement costs $O(\sqrt{\mathcal E})$. The regular reciprocal sum is at least $\log(1+A)-\log(1+h_e)-C$ by a bounded-mesh right sum starting at $1+h_e$. Combining gives
$$
 nc+nc^2\Delta\le \gamma(A-q\log(1+A))-(\gamma-.4)h_e-c_6\mathcal E
       + C(1+\log(1+h_e)+\sqrt{\mathcal E}+\mathcal E^{1/6}).
$$
Consequently $A=S_n+O(1)$, $h_e+\mathcal E=O(1)$ and $\Delta=O(1/n)$. All bin masses are now bounded. The same evaluation and misplaced-frequency calculation on all sites gives (1) by the whole-trace expansion with its error absorbed as above (or restore the bounded exceptional columns and use their bounded Hilbert–Schmidt norm in $L$).

Finally $z=K^{-1}f$ satisfies $z_i\ge p_i/b_i$. From $Kp\ge(2/5)\operatorname{diag}(b_i)f$,
$$
 2\Delta f^Tp=z^T[(5/2)Kp-f]\ge\sum d_i p_i^2(1-1/b_i)
 \ge (1-1/b_m) f^Tp .
$$
Enclosed mean density is smallest at the surface. Thus $H_0=b_m-1=O(1/n)$, completing the input checks.

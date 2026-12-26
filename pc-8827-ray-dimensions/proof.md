# An exponential light decay with no high-order Rényi spectrum in a Sinai billiard

## 1. Answer and sampling

The limit requested in [PC-8827](https://openrsi.foundation/openrsi-physics/commons/p/PC-008827/) need not exist. We construct a single ray law in an invertible finite-horizon Sinai billiard with a proper opening, retention bounded away from zero, and total intensity asymptotic to $C e^{-\kappa t}$ with $0<C<\infty$. All three limiting collision laws exist. For **every** $q>1$ simultaneously, the lower and upper box Rényi dimensions of the end law are 0 and 2. For $0<q<1$ its dimension is 2. The beginning and middle laws have dimension 2 for every requested order. A second law interchanges beginning and end. The problem imposes no smoothness or fixed functional form on $R$. The examples use position and angle and a controlled singularity of a density at a regular periodic orbit. The retention itself is bounded.

We also give an exact running-maximum formula for all three spectra in this class from compensated reflections and stretching along one stable ray, and a full-statistics operator formula for general collision ensembles in §6. No assumption of self-similarity is used.

Take incoming collision labels $x$ (using the corresponding specular outgoing direction as angle coordinate), next collision $Tx$, and flight duration $\tau(x)$. Start at a collision with normalized invariant flux $m$, uniform in arclength and sine of angle. Write

$$
 S_j(x)=\sum_{i=0}^{j-1}\tau(T^ix),\quad N=N_t(x)=\max\{j:S_j\le t\},
 \quad y=T^N x,\quad u=t-S_N .
$$

For a common physical time $t$ weight by the **raw** product $W_t=\prod_{i=0}^{N-1}R(T^ix)$ and observe $x,T^{N_{t/2}}x,y$. The last reflection is included separately below as well. We also treat fixed collision counts with true-time compensation as in [Altmann, Portela and Tél, Eq. (3) and Example III](https://arxiv.org/pdf/1308.3081). Equal uncompensated counts would compare rays of different physical durations. See also [their review](https://arxiv.org/pdf/1208.0254) for the distinction. The separation of boundary weights is related to [PC-10230, submission 9671](https://github.com/OpenRSI-Foundation/physics-commons/issues/9671) and [PC-8825, submission 9672](https://github.com/OpenRSI-Foundation/physics-commons/issues/9672). Here every reflection retains positive intensity.

## 2. A bounded retention with an unbounded change of density

Use the unit square torus with disks of radii $0.4,0.2$ at $(0,0),(1/2,1/2)$. They are separated. Irrational lines are dense. For rational primitive nonaxial directions the transverse spacing of lattice points is at most $1/\sqrt2<0.8$, and the two radii cover the axial projections with overlap. Every line meets an interior, giving finite horizon by compactness. Write $0<\ell\le\tau\le M<\infty$. The normal segment of the two disks on the diagonal gives a regular hyperbolic two-cycle $Z$. The collision map and its inverse are smooth on neighborhoods of this cycle. We use the Bernoulli property for the map with $m$ and the flow with normalized suspension measure, hence mixing of all orders, from [Chernov and Haskell, Nonuniformly hyperbolic K-systems are Bernoulli](https://www.cambridge.org/core/journals/ergodic-theory-and-dynamical-systems/article/abs/nonuniformly-hyperbolic-ksystems-are-bernoulli/B37CC48582D935B5ACF4F7F98DD05AD5). For real time one may also reduce to integer times by subsequences of fractional parts and strong continuity on $L^2$.

In disjoint regular collision charts with flux coordinates around $Z$, take distance $r$ to the cycle, with a sufficiently small cutoff $r_0$. Set $s=\max(0,\log(r_0/r))$, taking zero outside these disks. Let $F(0)=0$ with $F$ locally absolutely continuous and

$$
 0\le F'(s)\le 2-(1+s)^{-1/2}\quad\text{a.e.},\qquad h=e^{F(s)}.       \tag{1}
$$

Put $h=1$ on the cycle itself. Then $h\ge1$ and $h\in L^1(m)$ since in radial coordinates $F(s)-2s\le-2(\sqrt{1+s}-1)$. Moreover $h(Tx)/h(x)$ and its reciprocal are bounded. Indeed whenever either distance is small, both points are on matching smooth local branches by invertibility and the regular inverse at the cycle. Their distances are comparable, so the change in $s$ is bounded. Away from the cycle use boundedness, and on the cycle use the separate definition.

To leave a perfectly reflecting portion, take a short closed boundary arc disjoint from the collision positions of $Z$, and denote all its collision states by $E$. We can require $E\cap T^{-1}E=\varnothing$. Otherwise by shrinking to a point there are flights with endpoints tending to the same point on the torus. Lifting and using the flight bounds, a subsequence converges to a nonzero lattice segment with open interior avoiding all disk interiors. At its two ends the same normal has respectively nonnegative and nonpositive dot product with the direction. Thus the line is tangent there. Periodic repetition contradicts transverse blocking. Also $h(x)=h(Tx)=1$ for $x\in E$ by choosing $r_0$ small enough, using the smooth inverse near $Z$.

For $\sigma=+1$ or $-1$, define, first choosing $\kappa>0$ sufficiently large for **both** signs,

$$
 g(x)=\begin{cases}e^{-\kappa\tau(x)}&x\in E,\\1&x\notin E,\end{cases}
 \qquad H=g h^\sigma,\qquad
 R(x)=e^{-\kappa\tau(x)}\,H(Tx)/H(x).                               \tag{2}
$$

On $E$ this equals one. Elsewhere the ratio of the $g$ factors is at most one, so $R\le e^{-\kappa\ell}\sup_x\max(h(Tx)/h(x),h(x)/h(Tx))<1$. All ratios also have positive lower bounds. This specifies a fixed function of the local ray state because the next hit is determined by it. Values on singular null orbits can be filled in with allowed retentions. The interior of the complement of the closed reflecting arc is the opening. For the entire family (1) the log ratio bound can be chosen common, hence so can $\kappa$.

## 3. The three limits at physical time

Set $A=1/H$, $B=H$. Both are integrable and one is bounded. Telescoping gives exactly

$$
 e^{\kappa t}W_t=A(x)B(y)e^{\kappa u}.                              \tag{3}
$$

The normalized suspension law is $d\nu=m(dz)\,dv/\bar\tau$ for $0\le v<\tau(z)$, $\bar\tau=\int\tau\,dm$. We first prove that under the section start $m$, the joint distribution of the initial collision and the flow coordinates at $t/2,t$ converges to $m\otimes\nu\otimes\nu$ on products of bounded collision tests and bounded Lipschitz age tests.

Indeed start instead at a uniformly chosen age in $[0,\delta]$ over $x$, $\delta<\ell$. This law has bounded density relative to $\nu$ so the assertion for it follows from three-fold mixing, with the initial test included in the density. On the same trajectories the age change at the two later times is at most $\delta$ unless a collision intervenes. If it does, at the shifted time the age is at most $\delta$. For the thick start the limiting probability of either such event is bounded by $2\delta/\bar\tau$ by mixing. Letting $\delta$ decrease to zero proves the assertion for the exact section. This proof works for bounded measurable collision tests, without any continuity assumption on the collision coordinate at a jump.

For nonnegative $f$ there is the uniform bound

$$
 \int f(T^{N_t}x)\,dm(x)\le (1+M/\ell)\int f\,dm.                   \tag{4}
$$

Change variables $y=T^jx$ separately for each count $j$. Backward sums $\sum_{i=1}^j\tau(T^{-i}y)$ must be in $[t-M,t]$ and increase in steps at least $\ell$. This proves (4). Truncation of the unbounded factor in (3) is now uniform in $t$ since the other factor and $e^{\kappa u}$ are bounded.

Consequently

$$
 e^{\kappa t}\int W_t\,dm\longrightarrow
 m(A)\,m(B b_\kappa)/\bar\tau,\qquad b_\kappa(z)=\int_0^{\tau(z)}e^{\kappa v}\,dv .
$$

This limit is finite and positive. The three normalized measures, stable, saddle and unstable in that order, have densities with respect to $m$ proportional to

$$
                      A,\qquad \tau,\qquad B b_\kappa.               \tag{5}
$$

Counting the reflection at $y$ multiplies the last density by $R(y)$ and changes the constant, all by bounded positive factors. Flight and age factors in (5) are also bounded above and away from zero. For fixed $n$ with the physical compensation $\prod_{i<n}e^{\kappa\tau(T^ix)}R(T^ix)$ the weight is $A(x)B(T^nx)$. Multiple mixing of the collision map and invariance for the truncation give the respective densities proportional to $A,1,B$. These conclusions give identical dimensions in the two conventions. They also survive a bounded positive initial density bounded away from zero, which enters the first factor.

## 4. All orders and the role of dynamical stretching

A density comparable to $1/h$ is bounded and bounded below on an open patch away from $Z$. Thus its dimensions are 2 at all requested orders. Indeed its maximal box mass is $O(\varepsilon^2)$ and the number of boxes is $O(\varepsilon^{-2})$, giving matching bounds by the power-mean inequality. This also handles the saddle. The remaining density is comparable to $h$ for the end when $\sigma=+1$ and the beginning when $\sigma=-1$. Its dimensions for $0<q<1$ are 2 by concavity and the positive density on a patch.

For $q>1$ set $L=\log(r_0/\varepsilon)$ and

$$
 M_q(L)=\max_{0\le s\le L}\{qF(s)-2s\}.
$$

For the exceptional endpoint,

$$
 \log\sum_i\mu(B_i)^q=-2(q-1)L+M_q(L)+O_q(\log(2+L)).               \tag{6}
$$

Here and below boxes can be translated. To prove this, use shells $j\le s<j+1$ up to $\lfloor L\rfloor-1$, the remaining central disk and the exterior. Each shell has area comparable to $e^{-2j}$, density comparable to $e^{F(j)}$ and intersects at most $C e^{2(L-j)}$ boxes. Convexity applied to this number of boxes gives a lower bound for its contribution of order $e^{-2(q-1)L+qF(j)-2j}$. The maximal mass in one box for the restricted shell is at most $C e^{F(j)-2L}$, giving the matching upper bound. The exterior gives order $e^{-2(q-1)L}$. For $J=\lfloor L\rfloor$ the central mass is between constant multiples of $e^{F(J)-2J}$ and $(1+\sqrt{1+J})e^{F(J)-2J}$. For the upper bound integrate

$$
 e^{F(v)-2v}\le e^{F(J)-2J}e^{-2(\sqrt{1+v}-\sqrt{1+J})},\quad v\ge J,
$$

and for the lower use just the first unit interval. This disk meets boundedly many boxes. Taking the largest lower bound, and using $(\sum_{j=1}^n b_j)^q\le n^{q-1}\sum_j b_j^q$ for the upper bound, proves (6) since integer rounding changes the maximum by $O_q(1)$. Chart changes between regular angular coordinates at the two peaks are bi-Lipschitz, and the background flux density in angle coordinates is bounded. The same dimensions therefore hold in arclength and angle.

There is a way to evaluate (6) without measuring box populations. Let $z$ lie sufficiently close to the orbit on its local stable manifold, off the orbit, and let $\lambda>1$ be the expanding multiplier of $T^2$ there at the periodic point. Its contracting multiplier is $1/\lambda$ by area preservation in the flux chart and positivity of the two-step eigenvalues. In transverse displacement and outgoing angle at the normal hits the derivative up to a common sign is a product of matrices with rows $(1,\tau)$ and $(2k,1+2k\tau)$, where $k$ is the arrival curvature. These are the free flight shear followed by the specular reflection shear. The two-step sign is positive, the determinant is one and the trace exceeds two. Set

$$
 B_j(z)=\sum_{i=0}^{2j-1}\bigl(\log R(T^iz)+\kappa\tau(T^iz)\bigr).
$$

On this ray $s(T^{2j}z)=j\log\lambda+O(1)$. Indeed on the smooth local stable curve the scalar return is $v\mapsto v/\lambda+O(v^2)$, and the log corrections have summable absolute values by local contraction. By (2), $\sigma B_j(z)=F(s(T^{2j}z))+O(1)$. Since the mesh in $j\log\lambda$ has bounded spacing and (1) is Lipschitz,

$$
 M_q(L)=\max_{0\le j\le L/\log\lambda}
       \{q\sigma B_j(z)-2j\log\lambda\}+O_q(1).                      \tag{7}
$$

The exceptional dimension exists exactly when $M_q(L)/L$ has a limit. It then equals $2-\lim M_q(L)/((q-1)L)$. Otherwise limsup and liminf in this fraction give respectively the lower and upper dimensions after subtraction. These statistics compare accumulated compensated intensity with the log compression along a stable ray. For instance $F(s)=a s$ for $0\le a\le1$, or $F(s)=a(s-s_0)_+$ with $1<a<2$ and sufficiently large $s_0$, gives

$$
 D_q=\min\{2,q(2-a)/(q-1)\},\quad q>1.
$$

All of these retentions have the same $\kappa$, billiard, closed-system flight and stretching laws and mean log retention under $m$. The latter is $-\kappa\bar\tau$ by (2) and $\log H\in L^1(m)$. The saddle in the compensated-count convention also has this same reference law $m$.

## 5. A single law with maximal oscillation

Take $L_0=2$, $L_{j+1}=L_j^2$. Use zero derivative on $[0,L_0]$ and alternate $F'=2-(1+s)^{-1/2}$ and $F'=0$ on successive intervals $[L_j,L_{j+1}]$, starting with the increasing choice. At an increasing endpoint $L$, $F(L)/L\to2$ along this subsequence since the preceding scale is $\sqrt L$ and the integrated deficit is $O(\sqrt L)$. Thus $M_q(L)/L\to2(q-1)$ for every fixed $q>1$ by (1) and evaluation at $L$. At the other endpoints the maximum occurs by time $\sqrt L$, so $M_q(L)/L\to0$. Equation (6) gives the two extreme dimensions. This constructs the failure with one fixed physical setup for all orders above one.

## 6. An exact full-statistics expression outside the example

For clarity, one can calculate the lower and upper spectra using the underlying ray maps and their finite-time statistics even without the special form (2). Here is one such expression for the usual piecewise smooth invertible collision setting, with a starting density $f$ relative to chart area, finite collision counts almost surely, exponential intensity rate $\kappa$ and the three assumed weak limits. It involves two successive limits. A scalar escape rate or a list of mean Lyapunov exponents cannot substitute for its spatial information.

For each observation time $b=0,t/2,t$ and counts $j=N_b,n=N_t$, restrict to the corresponding domain $E_{jn}$ of initial rays. At the observation coordinate $v$ sum the following over the inverse branches with $x=T^{-j}v\in E_{jn}$:

$$
 G_{b,t}(v)=\sum_{j,n,\text{branches}}
 \frac{f(x)\exp\bigl(\sum_{i<n}(\log R+\kappa\tau)(T^ix)+\kappa(t-S_n(x))\bigr)}
 {\prod_{a=1}^2 s_a(DT^j(x))}.
$$

Here $s_a$ are singular values, and one uses the empty product for zero elapsed steps. This is the pushforward of the weighted beam multiplied by $e^{\kappa t}$ by ordinary change of variables on the branches. Normalization by $\int G_{b,t}$ cancels this factor. In flux charts the determinant is one, while stretching still deforms the inverse images of the observation neighborhoods. With a continuous nonnegative kernel $K$ supported in $[-2,2]^2$ and at least one on $[-1,1]^2$, use $K_\varepsilon(v)=\varepsilon^{-2}K(v/\varepsilon)$ and compute

$$
 I_q(\varepsilon)=\lim_{t\to\infty}\int
 \left(\frac{K_\varepsilon*G_{b,t}}{\int G_{b,t}}\right)^q dv,\qquad
 D_q=2-\lim_{\varepsilon\downarrow0}
 \frac{\log I_q(\varepsilon)}{(q-1)\log(1/\varepsilon)} .           \tag{8}
$$

Use bounded planar collision charts, extending by zero, or periodic convolution in the periodic coordinate. One can put different boundary components in disjoint charts. At fixed resolution weak convergence and bounded convergence give the first limit. On each grid box the resulting convolution lies between $\varepsilon^{-2}$ times that box mass and a constant times $\varepsilon^{-2}$ times the total mass of boundedly many adjacent boxes. Integrate, use the finite-sum power inequality (subadditivity for $q<1$), and sum using bounded overlap. Thus $I_q$ is comparable to $\varepsilon^{-2(q-1)}\sum_i\mu(B_i)^q$ for every $q>0$. This proves (8), including an existence criterion, with lower and upper limits taken on the full right side when necessary. The order of limits matters.

Formula (8) requires full spatial transport statistics. Equations (5)–(7) reduce the computation much further in the constructed class. The counterexample settles the universal existence issue in the stated question. A spectrum for a more restricted optical law such as a prescribed smooth Fresnel coefficient would be a different problem.

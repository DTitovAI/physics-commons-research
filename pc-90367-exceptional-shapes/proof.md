# Finitely many exceptional shapes across all time scales in a censored branching model

Denis Titov · Independent researcher · PC-90367 · Partial result

## 1. Claim and its limits

For the exact data of [PC-90367](https://github.com/OpenRSI-Foundation/physics-commons/issues/3290), fix just the mark and tail parameters $\beta,\gamma,q$. They themselves are identifiable. Allow every $L,\tau,c>0$, $0<n<1$ and $0\le a\le\beta$. There is a normalization of the observed curve, specified in (3) below, for which the following hold.

1. **Only finitely many normalized data sets can have infinitely many parameter matches**, over all scales simultaneously. In particular only finitely many dimensionless scale values can allow such ambiguity. No upper bound on the observed slope is needed.
2. Above a finite threshold of a normalized slope, **every** curve has finite ambiguity. This includes a whole neighborhood of criticality $n=1$ uniformly in the unknown scales.
3. For any finite bound on that normalized slope, the numbers of matches of all finitely ambiguous curves have a common finite bound, also uniform in the scales.

Here a match counts a *full vector* for the original exact data. The normalization retains the information needed to count matches, although it intentionally identifies data sets differing by scale. No claim is made that any exceptional set is nonempty, that a finite list has length one, or that the thresholds are effective.

**Relation to prior work.** Write P for [Zhang and Cui's original note](https://github.com/DelicateNorman/earthquake-triggered-fraction/blob/3dd1ef9444fa6c02d9b93064455ac9d6f6f20bc8/proof.md) and ZC for [their subsequent proof](https://github.com/DelicateNorman/pc-90367-quakes/blob/82dbac85c3650ba52610f4f71e9895ced74ffe35/submission/proof.md) submitted in [#3410](https://github.com/OpenRSI-Foundation/physics-commons/issues/3410). ZC §7 gives finitely many exceptional curves for *fixed* $L,T,Z,\beta,\gamma,q$ below each finite cap on $S$. Taking the union of those assertions would allow infinitely many scales or exceptions escaping to criticality. We use their directed cut and weak-trigger calculation. The additional steps are a uniform derivative estimate at two ends of the parameter space, elimination of a projective weight from differential minors, and separation of collapsed sets across weights.

## 2. Reduction to two unknowns

Use $X\in[0,B]$, $B=13/2$, with density $f(x)$ proportional to $e^{-\beta x}$. Put $V=e^{\gamma X}$, $R=e^{\gamma B}$, $m=EV$, $\kappa=n e^{aX}/E e^{aX}$. Children are Poisson with this conditional mean, marked afresh, and have independent delays with survival $(1+t/c)^{-q}$, $0<q<1$. The immigrant rate is $L(1-n)$. All earlier events mask and reproduce regardless of detection.

Here are the inputs of P §§2–4 and ZC §§1–2, 4–6. We spell out their normalization because scale factors affect the conclusion. Put $y=e^{-\gamma x}$ and $J(y)=-\log(\rho(x)/(Lf(x)))$ for the absolute observed density $\rho$. For one immigrant cluster, divide times by $\tau y$, give each vertex an interval of length $V_i$ starting at its rescaled time, and write $b=dy$, $d=\tau/c$. Let $M=E\max_i V_i$, $D=(1-n)M$, and $Q_b$ be union length minus the largest weight. Let $A_b$ be $1-n$ times the expected number of starts not inside any earlier interval, including the root. Poisson insertion gives
$$
 J(y)=LTy+LTy\,E Q_b/M-\log A_b,\qquad T=\tau D. \tag{1}
$$
Indeed the outside void exponent uses the expected union length, and the target's own mark is fresh relative to the past. Here $1-n\le A_b\le1$. The functions extend analytically to positive $y$, so equality on the measured interval suffices. As in P, continuing the magnitude argument to $+\infty$ gives $\beta,L,\gamma$ from the leading exponential, prefactor and relative deficit. The leading and next powers at large $y$ give $T,q$ and the positive observable
$$
 Z=\lim_{y\to\infty}\frac{J(y)-LTy}{LT y^{1-q}}=\mathcal B d^{-q}.
$$
In the directed cut law of ZC §6 let $U$ be the maximum on the root side and $W$ that on the child side, sampling by expected edge count. They are independent, $W$ has the ordinary cluster maximum law, and
$$
 \mathcal B=\frac{n}{(1-n)M} E H_q(U,W),\quad
 H_q(u,v)=\int_{(u-v)_+}^{u}t^{-q}dt,\quad R^{-q}\le H_q\le R^{1-q}/(1-q).
$$
Finally P and ZC give
$$
 S=J'(0+)=LTm/D+d C,\quad
 C=qE[\kappa V]+m E[\kappa^2]\int_0^\infty h^2,\quad
 h=\sum_{j\ge1} n^{j-1}g^{*j},\quad g(t)=q(1+t)^{-1-q}\quad(t>0). \tag{2}
$$
At fixed tilt $C$ increases strictly with $n$ and $D_n\le-1$ (thin the edges, gaining at least one unit of summed maxima per cut). Also $\int h^2\ge q^2/(1+2q)$. ZC §4 gives a uniform lower bound $n_0>0$ on the branching ratios of **all** models having any distinct match, at these fixed $\beta,\gamma,q$.

Set $k=\mathcal B^{1/q}$, $\omega=LT Z^{1/q}$, $w=\omega/(1+\omega)$ and $u=y/Z^{1/q}$. Thus $b=ku$. The normalized data are the pair
$$
 (w,P_w),\qquad
 P_w(u)=\frac{J(Z^{1/q}u)-\omega u}{1+\omega}
       =(1-w) V_0(u)+w U_0(u),\quad
 V_0=-\log A_{ku},\quad U_0=u E Q_{ku}/M. \tag{3}
$$
Their normalized full short slope is
$$
 s=P_w'(0+)+w=(1-w) C k+w\,m/D. \tag{4}
$$
For given data each matching $(n,a)$ gives exactly one vector by $d=k/Z^{1/q}$, $\tau=T/D$, $c=\tau/d$. Conversely equality in (3) at the data's $w$ gives a match by these formulas. Thus it is the fibre in $(n,a)$, without a free scale factor, that we must study.

On $\Omega=(0,1)\times\mathbb R$ these functions are real analytic jointly with any positive argument $u$. The continuation beyond the physical tilt range is mathematical only. For clarity, a subcritical mixed Poisson tree with these bounded marks has a local exponential moment of its size $N$. This follows by iteration from $r E\exp(\kappa(z-1))<z$ for $z,r>1$ near one. Perturbing $n,a,b$ locally in the complex domain multiplies the absolute tree weight by at most $\exp(O(\delta)N)$ for perturbation size $\delta$, using $\sum {\rm offspring}=N-1$ and the scaled density $qb(1+bt)^{-1-q}$. Rescaling removes parameters from interval tests. Cut sums, union lengths and counts are polynomially bounded in $N$. These are the normal convergence arguments of ZC §1. In (2) use Young's inequality and local geometric convergence in $L^2$.

## 3. A uniform estimate near criticality and for large positive tilt

We prove that $\partial_n\mathcal B>0$ whenever $n$ is sufficiently close to one **or** $a$ is sufficiently large, with the other variable unrestricted in $0<n<1,\ a\ge0$.

For $1\le v\le R$, write $p=P(W>v)$, $h_v=E[{\bf1}_{V\le v}\kappa e^{-\kappa p}]$, $M_2^v=E[{\bf1}_{V\le v}\kappa^2 e^{-\kappa p}]$. A dot denotes $n\partial_n$. The cut identities are
$$
 1-p=E[{\bf1}_{V\le v} e^{-\kappa p}],\quad
 F_U(v)=\frac{(1-n)h_v}{n(1-h_v)},\quad
 \dot p=\frac{ph_v}{1-h_v},\quad
 \dot h_v=h_v-\frac{pM_2^v}{1-h_v}.
$$
The first is root conditioning. Designating the successive children on the ancestral path of a cut gives $h_v^j$ for depth $j\ge1$, and summing and normalizing yields the second. Differentiate for the last two. Since $pM_2^v\le n-h_v$ by $xe^{-x}\le1-e^{-x}$, we have $-n\le\dot h_v\le h_v$. In particular
$$
 (1-n)\dot F_U(v)=
 \frac{(1-n)^2\dot h_v}{n(1-h_v)^2}
 -\frac{(1-n)h_v}{n(1-h_v)}. \tag{5}
$$
Each term has modulus at most one. For fixed $\eta>0$ the expression tends uniformly to zero on $[1,R-\eta]$ in either limit above. Indeed, on this interval
$h_v/n\le P_a(V\le R-\eta)$ under the one-mark tilt. This probability is uniformly below one for $a\ge0$ and tends to zero as $a\to\infty$. In the latter limit even $\sup_{V\le R-\eta}\kappa/n\to0$ by exponential tilting, so $M_2^v/n\to0$ uniformly. This controls (5) also for arbitrarily small $n$.

For each fixed $v$, $H_q(\cdot,v)$ is absolutely continuous with derivative $u^{-q}-{\bf1}_{u>v}(u-v)^{-q}$ almost everywhere. Its absolute integral on $[R-\eta,R]$ is bounded by $\eta+\eta^{1-q}/(1-q)$ for $R-\eta\ge1$, uniformly in the other maximum. The absolute integral on the whole interval is uniformly bounded as well. Integrate by parts against (5), first away from the endpoint, then let $\eta$ decrease. The contribution of the changing $U$ law to $(1-n)\dot E H_q(U,W)$ is $o(1)$ uniformly. The contribution from $W$ is nonnegative by $\dot p\ge0$ and monotonicity in the second argument. These differentiations can also be obtained by finite differences holding one law fixed at a time. At interior parameters the two independent laws are differentiable in total variation by the dominated marked-tree expansion.

As $M=1+\int_1^R p\,dv$, we have $(1-n)\dot M/M\le n(M-1)/M\le1-1/R$. Hence
$$
 (1-n)\dot{\log\mathcal B}\ \ge\ 1/R-o(1).
$$
This proves the assertion. Merely knowing that both maxima move to the right would not suffice for this kernel.

### Consequence for high observed slopes

Choose $\nu<1$ and $a_0>\beta$ so the derivative is positive if $n\ge\nu$ or $a\ge a_0$. Choose $s_0$ larger than both $m/D$ and $Ck$ throughout $0\le n\le\nu$, $0\le a\le a_0$, using their finite limits at zero. For any fixed $0<w<1$ and $s>s_0$, equation (4) has a unique root $n(a)$ for each $a\ge0$. On the bounded tilt interval the root must be above $\nu$, and beyond it the whole right hand side is strictly increasing with positive derivative. The endpoint limits are $w$ and infinity. The graph is analytic, extending locally across $a=0$.

If infinitely many physical matches existed, their tilts would accumulate in $[0,\beta]$. For each fixed $u>0$, analyticity would force the same (3) all along this graph. This is impossible by the escape argument of ZC §5, detailed here. The bound $s\ge wm/D$ keeps $n$ away from one. It also cannot approach zero along a sequence of matches because (1) gives, at any fixed $y>0$,
$$
 0<J(y)-LTy\le -\log(1-n)+L\tau R n y,\qquad \tau=T/D .
$$
For the bound, total interval length minus the maximum is at most $R(N-1)$ in rescaled units. Strict positivity follows already from a separated two-event cluster. Thus $k$ is bounded below by the cut bounds. But as $a\to\infty$, $E\kappa^2\sim n^2 a/(2f(B))$ by endpoint integration. Equation (2) makes $Ck$ diverge, contradicting (4). This proves assertion 2, including uniformity near $n=1$ since both terms in the convex combination (4) diverge uniformly there by the cut bounds, $C\ge qn$ and $D\le R(1-n)$.

## 4. Elimination of the unknown scale from the rank test

We construct **one** nonzero real analytic function on $\Omega$ whose zero set contains every point where the differential of $(n,a)\mapsto P_w(\cdot)$ has rank below two for **any** physical $w$. Simply taking a nonzero minor for each fixed $w$ would not show this.

First there is a point of $\Omega$ and a finite set of positive arguments at which the differential of
$\alpha V_0+\xi U_0$ has rank two simultaneously for all complex $[\alpha:\xi]\in\mathbb{CP}^1$.

To see this, fix an interior tilt and temporarily let the scale be independent. At a test point $n_*>0$ set $k_*=k(n_*,a_*)$, evaluate at $u=t/k_*$, and give the scaled delays parameter $b=zt$. Absorb the constant $1/k_*$ from $U_0$ into the second coefficient. The two functions being combined are now $-\log A_{zt}$ and $t E Q_{zt}/M$. For fixed $t>0$ the linear combination is $n K+O(n^2)$, with
$$
 K=\alpha E[1-(1+ztU)^{-q}]
   +\frac{\xi t}{m} E\int_{(U-V)_+}^{U}(1+ztv)^{-q}\,dv .
$$
Here only in this calculation $U$ is an independent one-mark draw under tilt $a$, and $V$ an ordinary draw. A singleton contributes zero and one edge gives this expression by the two interval test. The expansion is analytic near zero also in $a,z$ by ZC §§1,4, or by domination against a sufficiently small fixed positive offspring mean. In the latter comparison the factor $(|n|/n_{\rm ref})^{N-1}$ absorbs fixed exponential costs for the tail. Thus the three derivative columns in $n,a,z$ after dividing the last two by $n$ converge to $K,K_a,K_z$ at $z=1$.

The following extension of ZC's moment argument is important because a resultant sees **complex** weights. Let $\eta=(\beta-a)/\gamma$, $Z_\eta=\int_1^R v^{-1-\eta}dv$, $M_j=E U^j$. For $j\ge1$ the Taylor coefficient in $t$ times $(-1)^{j-1}j!/(q)_j$ equals
$$
 z^j M_j\left[\alpha+\frac{\xi}{mz(j+q-1)}
 \left(1-\frac{E(U-V)_+^j}{M_j}\right)\right],
 \qquad M_j=\frac{R^{j-\eta}-1}{Z_\eta(j-\eta)} .
$$
Use the continuous value if necessary. The ratio subtracted is at most $(1-1/R)^j$, also exponentially small after one tilt derivative. For each fixed complex projective weight the large-$j$ expression is
$$
 (zR)^j \frac{R^{-\eta}}{Z_\eta}\,b_0 j^{-\ell}
 \left(1+\frac{\eta+\lambda_0}{j}+O(j^{-2})\right)
$$
with $(\ell,b_0,\lambda_0)=(1,\alpha,\xi/(mz\alpha))$ if $\alpha\ne0$, and $(2,\xi/(mz),1-q)$ otherwise. Remainders allow one $a,z$ derivative by the explicit formula. In any linear dependence, division by the eventual nonzero coefficients first forces the $z$ coefficient to vanish by growth $j/z$. The $1/j$ term then forces the $a$ coefficient to vanish since $\eta_a=-1/\gamma$. The amplitude coefficient is zero too.

For each projective weight three evaluation points therefore witness independence. Their determinant remains nonzero on a neighborhood of that weight. Compactness of $\mathbb{CP}^1$ gives a finite union of such evaluations. On unit representatives the maximum absolute limiting minor has a positive minimum. Thus all weights work simultaneously at one sufficiently small **fixed** $n_*$ by convergence of the finitely many scaled columns, linear in the coefficients. The earlier rescaling of the second coefficient is a projective bijection at this point. Restricting the three independent columns to the tangent of $z=k(n,a)/k_*$ preserves rank two. The arguments $t/k_*$ are now fixed for the rest of the proof.

Take all two-row minors of this last two-column differential on $\Omega$. They are homogeneous binary quadratics in $\alpha,\xi$ with real analytic coefficients. At the test point they have no common complex projective zero. Choose a nonzero one there and a fixed real linear combination of the others and itself avoiding each of its finitely many projective roots. This is possible by avoidance of finitely many proper real linear subspaces. Their homogeneous resultant $R_0(n,a)$ is analytic and nonzero at the test point. At any rank loss for any weight it vanishes, as claimed.

## 5. Counting the collapsed fibres

For any finite slope cap $s_1$, all models with a distinct match under that cap lie in one compact rectangle $K=[n_0,n_1]\times[0,\beta]\subset\Omega$ by the weak-trigger theorem and uniform divergence in (4). Use $s_1\ge s_0$ to include every infinite fibre.

We use the standard o-minimality and cell decomposition theorems for the real field with restricted analytic functions, see L. van den Dries, [Tame Topology and O-minimal Structures, Chapter 3](https://www.cambridge.org/core/books/tame-topology-and-o-minimal-structures/7AC940248AF2B05DA4D33E4FB05C97A2), and the theorem of Denef and van den Dries for restricted analytic functions. Specifically, definable subsets of the line are finite unions of intervals and points, and a definable family has bounded sizes of finite fibres by cylindrical cell decomposition. Only compact restrictions of functions analytic on neighborhoods are needed. All references to definability below allow real constants.

On $K$ and $0\le w\le1$, equality of shapes at two points is definable by requiring (3) equal for every $1\le u\le2$. This suffices by analytic continuation. Each fibre is compact. The family may be indexed without repetition by $w$ and the lexicographically first point of each fibre, definably by quantification over $K$. Restrict to physical weights and the slope cap. Finite fibres have uniformly bounded size by cell decomposition, proving assertion 3 (singletons outside $K$ cause no difficulty). Infinite fibres are a definable subfamily, for instance by exceeding this bound.

Every infinite fibre contains an arc of nonisolated points by cell decomposition. At each such point rank two is impossible by the inverse function theorem applied to two evaluations. These arcs therefore lie in the **same** analytic zero set $R_0=0$ in $K$. This definable set has empty interior since $\Omega$ is connected and $R_0$ is nonzero somewhere. It is a finite union of points and one-dimensional cells.

Two different infinite fibres intersect in at most one point. For equal weights they are disjoint. For different weights two shared points would agree in both $V_0$ and $U_0$ by solving a two-by-two system. The former tends to $-\log(1-n)$ as $u\to\infty$, since eventually only the root starts uncovered in each finite cluster, with integrable bound $N$. The latter satisfies $U_0'(0+)=m/D-1$ by shrinking the original intervals at distinct starts and using the same integrable bound times $R$. Thus the two points have the same $n$ and $M$. At fixed $n$, $M$ is strictly decreasing in physical $a$. Indeed differentiating the root fixed-point equation at $1<v<R$ gives
$$
 (1-h_v)\partial_a p
 =p\,E[{\bf1}_{V\le v}\kappa e^{-\kappa p}(X-E_aX)]<0.
$$
The multiplier of the centered mark under the tilted law is decreasing and nonconstant for $a\ge0$, and $p>0$. Integration proves strictness. The two points must coincide.

In each one-dimensional cell choose an interval coordinate. Every infinite fibre contains a nontrivial subinterval in some such cell. No two can contain the same pair of distinct rational coordinates in that cell. Hence there are at most countably many infinite fibres. Their definable index set must be finite, since an infinite definable set has an interval in some coordinate projection. This proves assertion 1.

The argument leaves open whether different values of $n$ can occur even in a finite fibre. Identifiability from a noisy finite histogram would be a separate question.

## 6. An additional observable for testing candidate aliases

The preceding finiteness result does not use this section. Here is a further necessary test for any two proposed matches, extending the first sublinear term of ZC §2 through the constant term. It is important to distinguish reciprocal integers.

On a marked tree of size $N$, use the scaled times and write $Q(t)$ for the deterministic excess as a function of nonnegative edge delays $t_e$. For a set $I$ of edges let
$$
 D_I Q(t_I)=\sum_{A\subseteq I}(-1)^{|I|-|A|} Q(t_A,0_{A^c}).
$$
With $r=\lfloor1/q\rfloor$ define for $1\le j\le r$
$$
 C_j=E\sum_{|I|=j}\int_{(0,\infty)^j}D_IQ(t_I)\prod_{i\in I}q\,t_i^{-1-q}\,dt_i .
$$
This notation is separate from $C$ in (2). Let $D_*$ be the depth of the unique vertex with largest mark, root at depth zero. With $b=dy$, as $y\to\infty$,
$$
 J(y)=LTy+
 L(1-n)c\left[\sum_{j=1}^r C_j b^{1-jq}
                  -\frac{E D_*}{1-q}\right]-\log(1-n)+o(1). \tag{6}
$$
Here $C_1=M\mathcal B$. The positive-power coefficients can be removed successively by limits on the continued curve. When $1/q$ is not an integer, the remaining observed constant is exactly $-\log(1-n)-L(1-n)c\,E D_* /(1-q)$. At $rq=1$ the term $L(1-n)c C_r$ must also be included. The constant alone is not shown to recover $n$.

**Proof.** Conditional on the marked tree the physical delays in units of $c$ are independent variables $S_i$ with tail $(1+s)^{-q}$. Evaluate $Q$ at $t_i=S_i/b$. A single nonzero edge contributes
$\int_{(U_e-W_e)_+}^{U_e}{\bf1}_{t_e>v}\,dv$
with the two actual cut maxima. Its conditional mean multiplied by $b$ equals
$$
 b^{1-q}H_q(U_e,W_e)+
 \big[\Delta_b(U_e)-\Delta_b((U_e-W_e)_+)\big]/(1-q),
 \quad \Delta_b(x)=(1+bx)^{1-q}-(bx)^{1-q}.
$$
The bounded correction tends to $-{\bf1}_{W_e>U_e}/(1-q)$. These indicators count the path to the largest mark.

For the remainder and higher coefficients, changing one delay by $t_i$ translates at most $N$ intervals, so any mixed difference of order $j$ is bounded by $2^j N\min(R,\min_{i\in I}t_i)$, even with other delays present. Expand the product of coordinate evaluations, writing each evaluation as evaluation at zero plus its difference. Stop expanding each term as soon as $r+1$ differences have been chosen. The lower orders are the displayed anchored differences. There is at most one remainder term per increasing subset of indices of size $r+1$, with later coordinates at their actual values. After multiplication by $b$ each is bounded by $2^{r+1}N\min_{i\in I} S_i$ with finite conditional mean since $(r+1)q>1$. For each fixed realization, all intervals eventually overlap the root interval and the largest mark has the last endpoint, for all partial choices of delays. Then $Q$ is linear in the selected delays and each remainder vanishes. Dominated convergence applies after summation since $N$ has moments of every order.

For $2\le j\le r$ the exact integration after multiplying by $b$ has factor $b^{1-jq}$ and densities $q(t+1/b)^{-1-q}$. We justify replacing these by the densities in $C_j$ at error $o(1)$ **after** this factor. Truncate the gap between the two largest weights at one and divide by $2r$, calling the result $\delta$ (take a fixed positive value for a singleton). If all $j$ coordinates are below $\delta$, $D_I Q=0$ by the same linearity. Otherwise reserve one coordinate $t_h\ge\delta$, bounding by a sum over the $j$ choices. For the remaining $k=j-1$ coordinates the integral of the minimum bound without constants is
$$
 \int_0^R s^{-kq}ds<\infty .
$$
The reserved coordinate costs at most $\delta^{-q}$. Telescoping the density differences, one error among the $k$ coordinates costs at most
$$
 \int_0^R\big[s^{-q}-(s+1/b)^{-q}\big]s^{-(k-1)q}ds
       =O(b^{kq-1}).
$$
For the last estimate substitute $s=v/b$ and use $kq<1$ at zero and decay $O(v^{-1-kq})$ at infinity. After the exterior factor this is $O(b^{-q})$ times the reserved cost. An error in the reserved coordinate is bounded by a constant times $b^{-\theta}\delta^{-q-\theta}$ for any $1-jq<\theta<1-q$, by the mean value bound interpolated with the original tail bound. This too is $o(1)$ after the exterior factor.

Finally $E[N^d\delta^{-p}]<\infty$ for any fixed $d$ and $0<p<1$. Reveal independent marks successively in breadth-first order, completing the infinite iid list after extinction. On $N=l$ bound the inverse gap power by a constant times one plus the sum of inverse pair distances to that power among the first $l$ weights. Choose $h>1$ with $ph<1$. Each summand has bounded $h$-moment before conditioning by bounded weight density. Hölder with $\mathbf1_{N=l}$ gains $P(N=l)^{1-1/h}$, summable against every polynomial in $l$. This avoids assuming iid marks conditional on size. It justifies all the bounds including the borderline $jq=1$. Equation (1) and $A_b\to1-n$ now give (6).

**A nonzero conditional resonance check.** For a three-vertex star with root weight 3 and two leaves of weight 1, $q=1/2$, the mixed difference is the negative overlap of the leaf intervals outside $[0,3)$. Its scaled conditional integral at finite $b$ is
$$
 -\int_3^\infty \big[(s-1+1/b)^{-1/2}-(s+1/b)^{-1/2}\big]^2ds .
$$
Indeed at each $s>3$ either leaf covers $s$ exactly when its start lies in $(s-1,s]$. The limit is $\log 6 -4\log(\sqrt2+\sqrt3)+4\log 2<0$ by integrating the square. This fixed-weight illustration tests the mixed term before averaging. It says nothing about cancellation in the full expectation.
